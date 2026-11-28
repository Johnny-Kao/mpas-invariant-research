"""Released-source, real-mesh numerical operator probe; not a full MPAS run."""
import ctypes as ct
import hashlib
import json
import pathlib
import subprocess
import sys

import netCDF4
import numpy as np

sha = "f34984b2c89353cf31c235b08d3b4acd96b37bb3"
source = pathlib.Path(sys.argv[1])
mesh = pathlib.Path(sys.argv[2])
assert subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip() == sha
path = source / "src/operators/mpas_rbf_interpolation.F"
lines = path.read_text().splitlines()
def extract(a, b, name):
    part = "\n".join(lines[a-1:b])
    assert name.lower() in lines[a-1].lower(), (a, lines[a-1])
    return part
parts = [
    extract(1079, 1145, "subroutine mpas_rbf_interp_func_3D_plane_vec_const_dir_comp_coeffs"),
    extract(1369, 1376, "function evaluate_rbf"),
    extract(1527, 1559, "subroutine mpas_set_up_vector_dirichlet_rbf_matrix_and_rhs"),
    extract(1670, 1698, "subroutine mpas_legs"),
    extract(1782, 1846, "subroutine elgs"),
]
wrapper = """module released_rbf
use iso_c_binding
implicit none
integer, parameter :: RKIND=c_double
contains
""" + "\n".join(parts) + """
subroutine coefficients_c(n, points, normals, center, alpha, basis, coeffs) bind(C)
integer(c_int), value :: n
real(c_double), intent(in) :: points(n,3), normals(n,3), center(3), alpha, basis(2,3)
real(c_double), intent(out) :: coeffs(n,3)
call mpas_rbf_interp_func_3D_plane_vec_const_dir_comp_coeffs(n,points,normals,center,alpha,basis,coeffs)
end subroutine
end module
"""
pathlib.Path("released_rbf.f90").write_text(wrapper)
subprocess.run(["gfortran", "-O2", "-g", "-fcheck=all", "-ffpe-trap=invalid,zero,overflow", "-fPIC", "-shared", "released_rbf.f90", "-o", "released_rbf.so"], check=True)
lib = ct.CDLL(str(pathlib.Path("released_rbf.so").resolve()))
lib.coefficients_c.argtypes = [ct.c_int] + [ct.POINTER(ct.c_double)] * 6
lib.coefficients_c.restype = None
def native(p, n, c, alpha, basis):
    args = [np.asfortranarray(a, dtype=np.float64) for a in (p,n,c,np.array([alpha]),basis)]
    result = np.empty((len(p),3), order="F")
    lib.coefficients_c(len(p), *(x.ctypes.data_as(ct.POINTER(ct.c_double)) for x in [*args,result]))
    return result
def normalize(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)

with netCDF4.Dataset(mesh) as d:
    def coordinates(s):
        return np.stack([np.asarray(d[f"{a}{s}"][:], dtype=np.float64) for a in "xyz"], axis=1)
    centers, edges = coordinates("Cell"), coordinates("Edge")
    edge_cells = np.asarray(d["cellsOnEdge"][:], dtype=np.int64) - 1
    cell_edges = np.asarray(d["edgesOnCell"][:], dtype=np.int64) - 1
    count = np.asarray(d["nEdgesOnCell"][:], dtype=np.int64)
assert np.all(edge_cells >= 0), "global mesh required"
normals = normalize(centers[edge_cells[:,1]] - centers[edge_cells[:,0]])
rng = np.random.default_rng(523)
# Independent direct solve and invariant checks on a fixed stratified subset;
# include all non-hexagonal cells, poles, and random ordinary cells.
ids = np.unique(np.r_[np.where(count != 6)[0], np.argsort(centers[:,2])[:20],
                      np.argsort(centers[:,2])[-20:], rng.choice(len(centers), min(4096,len(centers)), replace=False)])
stats = dict(cells=len(ids), mesh_cells=len(centers), source_sha=sha,
             source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
             max_constant_error=0., max_oracle_error=0., max_basis_rotation_error=0.,
             max_permutation_error=0., max_condition=0.)
for i in ids:
    idx = cell_edges[i,:count[i]]
    assert np.all(idx >= 0)
    p, n, c = edges[idx], normals[idx], centers[i]
    r = normalize(c)
    t = normalize(n[0] - np.dot(n[0],r)*r)
    basis = np.stack([t, normalize(np.cross(r,t))])
    alpha = np.linalg.norm(p-c,axis=1).mean()
    out = native(p,n,c,alpha,basis)
    # Independent saddle-point system, using centered coordinates; exact in real arithmetic.
    xy = (p-c)@basis.T
    uv = n@basis.T
    dist2 = np.sum((xy[:,None,:]-xy[None,:,:])**2,axis=-1)/alpha**2
    kernel = (1+dist2)**-0.5*(uv@uv.T)
    mat = np.block([[kernel,uv],[uv.T,np.zeros((2,2))]])
    rhs = np.vstack([uv / np.sqrt(1+np.sum(xy**2,axis=1)/alpha**2)[:,None],np.eye(2)])
    oracle = np.linalg.solve(mat,rhs)[:len(idx)]@basis
    const = out.T @ n @ basis.T
    angle = 0.731
    rot = np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
    rotated = native(p,n,c,alpha,rot@basis)
    perm = rng.permutation(len(idx))
    reordered = native(p[perm],n[perm],c,alpha,basis)
    stats["max_constant_error"] = max(stats["max_constant_error"], float(np.max(np.abs(const-basis.T))))
    stats["max_oracle_error"] = max(stats["max_oracle_error"], float(np.max(np.abs(out-oracle))))
    stats["max_basis_rotation_error"] = max(stats["max_basis_rotation_error"], float(np.max(np.abs(out-rotated))))
    stats["max_permutation_error"] = max(stats["max_permutation_error"], float(np.max(np.abs(out[perm]-reordered))))
    stats["max_condition"] = max(stats["max_condition"],float(np.linalg.cond(mat)))
print(json.dumps(stats, indent=2))
pathlib.Path("rbf-results.json").write_text(json.dumps(stats,indent=2)+"\n")
assert all(np.isfinite(v) for k,v in stats.items() if k.startswith("max_"))
# Threshold is a screening gate, not an operational forecast-accuracy criterion.
assert max(stats[k] for k in ("max_constant_error","max_oracle_error","max_basis_rotation_error","max_permutation_error")) < 1e-9
