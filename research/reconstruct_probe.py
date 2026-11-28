"""CPU-only screening of loop fusion on an official global mesh; not a full model benchmark."""
import ctypes as ct
import json
import pathlib
import runpy
import subprocess
import sys
import time

import numpy as np

ctx = runpy.run_path(str(pathlib.Path(__file__).with_name("rbf_mesh_probe.py")))
source = pathlib.Path(sys.argv[1])
lines = (source / "src/operators/mpas_vector_reconstruction.F").read_text().splitlines()
assert "loop over cell centers" in lines[269]
assert "enddo   ! iCell" in lines[298]
assert "clat = cos" in lines[309]
assert "end do" in lines[320]
base = "\n".join(lines[269:337])
# Retain each cell's arithmetic and edge accumulation order; move the local
# spherical projection into the same cell iteration. This is a prototype,
# not a proposed upstream patch.
fused = "\n".join(lines[270:298] + lines[309:321] + lines[298:301])
def routine(name, body):
    return f"""
subroutine {name}(nCells,nEdges,nVertLevels,maxEdges,nEdgesOnCell,edgesOnCell,coeffs_reconstruct,u,latCell,lonCell, &
  uReconstructX,uReconstructY,uReconstructZ,uReconstructZonal,uReconstructMeridional) bind(C)
integer(c_int), value :: nCells,nEdges,nVertLevels,maxEdges
integer(c_int), intent(in) :: nEdgesOnCell(nCells),edgesOnCell(maxEdges,nCells)
real(c_double), intent(in) :: coeffs_reconstruct(3,maxEdges,nCells),u(nVertLevels,nEdges),latCell(nCells),lonCell(nCells)
real(c_double), intent(out) :: uReconstructX(nVertLevels,nCells),uReconstructY(nVertLevels,nCells), &
 uReconstructZ(nVertLevels,nCells),uReconstructZonal(nVertLevels,nCells),uReconstructMeridional(nVertLevels,nCells)
integer :: iCell,iEdge,i,k
real(c_double) :: clat,slat,clon,slon
logical :: on_a_sphere,lACCLocal
on_a_sphere=.true.
lACCLocal=.false.
!$omp parallel private(iCell,iEdge,i,k,clat,slat,clon,slon)
{body}
!$omp end parallel
end subroutine
"""
text = """module probe
use iso_c_binding
use omp_lib
implicit none
contains
subroutine mpas_threading_barrier()
!$omp barrier
end subroutine
subroutine set_threads(n) bind(C)
integer(c_int), value :: n
call omp_set_dynamic(.false.)
call omp_set_num_threads(n)
end subroutine
""" + routine("baseline",base) + routine("candidate",fused) + "\nend module\n"
pathlib.Path("reconstruct_probe.f90").write_text(text)
subprocess.run(["gfortran","-O3","-fopenmp","-ffp-contract=off","-shared","-fPIC","reconstruct_probe.f90","-o","reconstruct_probe.so"],check=True)
lib=ct.CDLL(str(pathlib.Path("reconstruct_probe.so").resolve()))
lib.set_threads.argtypes=[ct.c_int]
lib.set_threads.restype=None
for f in (lib.baseline,lib.candidate):
    f.argtypes=[ct.c_int]*4+[ct.c_void_p]*11
    f.restype=None
centers, edges, normals, cell_edges, count = (ctx[k] for k in ("centers","edges","normals","cell_edges","count"))
native, normalize = ctx["native"],ctx["normalize"]
nc,ne,nlev,m=len(centers),len(edges),55,cell_edges.shape[1]
weights=np.zeros((3,m,nc),order="F")
for i in range(nc):
    idx=cell_edges[i,:count[i]]
    p,n,c=edges[idx],normals[idx],centers[i]
    r=normalize(c)
    t=normalize(n[0]-np.dot(n[0],r)*r)
    basis=np.stack([t,normalize(np.cross(r,t))])
    weights[:,:count[i],i]=native(p,n,c,np.linalg.norm(p-c,axis=1).mean(),basis).T
counts=np.ascontiguousarray(count,dtype=np.int32)
conn=np.asfortranarray(cell_edges.T+1,dtype=np.int32)
lat=np.arcsin(np.clip(normalize(centers)[:,2],-1,1))
lon=np.arctan2(centers[:,1],centers[:,0])
# Manufactured smooth velocity field on real mesh, not a real-weather snapshot.
wind=normals@np.array([12.,-4.,3.])
u=np.asfortranarray((1.+np.arange(nlev)[:,None]/nlev)*wind[None,:])
out=[[np.empty((nlev,nc),order="F") for _ in range(5)] for _ in range(2)]
args=[counts,conn,weights,u,lat,lon]
def run(which):
    f=(lib.baseline,lib.candidate)[which]
    f(nc,ne,nlev,m,*[ct.c_void_p(a.ctypes.data) for a in [*args,*out[which]]])
res={"mesh_cells":nc,"levels":nlev,"scope":"extracted CPU operator, real mesh, manufactured field; no model-wide or GPU speedup claim","cases":[]}
for threads in (1,4):
    lib.set_threads(threads)
    run(0);run(1)
    bfb=all(np.array_equal(a,b) for a,b in zip(*out))
    error=max(float(np.max(np.abs(a-b))) for a,b in zip(*out))
    samples=[[],[]]
    for trial in range(6):
        for which in ((0,1,1,0) if trial%2==0 else (1,0,0,1)):
            start=time.perf_counter()
            for _ in range(3):
                run(which)
            samples[which].append((time.perf_counter()-start)/3)
    med=[float(np.median(s)) for s in samples]
    res["cases"].append({"threads":threads,"bitwise_equal":bfb,"max_abs_error":error,"baseline_seconds":samples[0],"candidate_seconds":samples[1],"median_seconds":med,"kernel_speedup":med[0]/med[1]})
print(json.dumps(res,indent=2))
pathlib.Path("reconstruct-results.json").write_text(json.dumps(res,indent=2)+"\n")
assert all(c["bitwise_equal"] for c in res["cases"]), "bitwise identity gate failed"
