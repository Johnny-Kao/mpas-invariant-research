"""Native polynomial-fit screening on released MPAS source and official mesh geometry."""
import ctypes as C
import pathlib, subprocess, sys, json
import netCDF4
import numpy as np
src=pathlib.Path(sys.argv[1]); mesh=pathlib.Path(sys.argv[2])
sha="f34984b2c89353cf31c235b08d3b4acd96b37bb3"
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
def extract(path,a,b,needle):
    l=(src/path).read_text().splitlines()
    assert needle.lower() in l[a-1].lower(),l[a-1]
    return "\n".join(l[a-1:b])
g="src/operators/mpas_geometry_utils.F"; m="src/operators/mpas_matrix_operations.F"; a="src/core_init_atmosphere/mpas_atm_advection.F"
parts=[extract(g,27,72,"function mpas_sphere_angle"),extract(g,131,154,"function mpas_arc_length"),
       extract(g,239,296,"subroutine mpas_poly_fit_2").replace("use mpas_matrix_operations","! extracted dependency below"),
       extract(m,456,498,"subroutine mpas_migs"),extract(m,501,564,"subroutine mpas_elgs"),
       extract(a,567,614,"subroutine poly_fit_2"),extract(a,633,675,"subroutine migs")]
# Locate exact end of atmospheric elimination routine rather than assume line number.
l=(src/a).read_text().splitlines(); end=next(i for i in range(677,len(l)) if "end subroutine elgs" in l[i].lower())
parts.append("\n".join(l[677:end+1]))
# Retain original routine body, substitute only logging dependency with a fatal guard.
parts=[ "\n".join("         error stop 'invalid fit dimensions'" if line.lstrip().startswith("call mpas_log_write") else line for line in p.splitlines()) for p in parts]
wrapper="""module fit_probe
use iso_c_binding
implicit none
integer, parameter :: RKIND=c_double
contains
"""+ "\n".join(parts)+"""
subroutine fits(n,m,a,w,b,c) bind(C)
integer(c_int), value :: n,m
real(c_double), intent(in) :: a(25,25),w(25,25)
real(c_double), intent(out) :: b(25,25),c(25,25)
call mpas_poly_fit_2(a,b,w,m,n,25)
call poly_fit_2(a,c,w,m,n,25)
end subroutine
subroutine coordinates(n,points,radius,xy) bind(C)
integer(c_int), value :: n
real(c_double), intent(in) :: points(3,n),radius
real(c_double), intent(out) :: xy(2,n)
real(c_double) :: theta,pii
integer :: i
pii=2.*asin(1.0)
theta=pii/2.
if(points(3,1)/=1.0_RKIND) theta=pii/2.-mpas_sphere_angle(points(1,1),points(2,1),points(3,1), &
 points(1,2),points(2,2),points(3,2),0.0_RKIND,0.0_RKIND,1.0_RKIND)
xy(:,1)=0
do i=2,n
 if(i>2) theta=theta+mpas_sphere_angle(points(1,1),points(2,1),points(3,1), &
 points(1,i-1),points(2,i-1),points(3,i-1),points(1,i),points(2,i),points(3,i))
 xy(1,i)=cos(theta)*radius*mpas_arc_length(points(1,1),points(2,1),points(3,1),points(1,i),points(2,i),points(3,i))
 xy(2,i)=sin(theta)*radius*mpas_arc_length(points(1,1),points(2,1),points(3,1),points(1,i),points(2,i),points(3,i))
end do
end subroutine
end module
"""
pathlib.Path("fit_probe.f90").write_text(wrapper)
subprocess.run(["gfortran","-O2","-fcheck=all","-ffpe-trap=invalid,zero,overflow","-ffree-line-length-none","-fPIC","-shared","fit_probe.f90","-o","fit_probe.so"],check=True)
lib=C.CDLL(str(pathlib.Path("fit_probe.so").resolve()))
lib.fits.argtypes=[C.c_int,C.c_int]+[C.c_void_p]*4;lib.fits.restype=None
lib.coordinates.argtypes=[C.c_int,C.c_void_p,C.c_void_p,C.c_void_p];lib.coordinates.restype=None
def fit(X):
    n=len(X)
    a=np.zeros((25,25),order="F"); a[:n,:6]=X
    w=np.asfortranarray(np.eye(25))
    b=np.empty_like(a); c=np.empty_like(a)
    lib.fits(6,n,*(v.ctypes.data for v in (a,w,b,c)))
    return b[:6,:n],c[:6,:n]
with netCDF4.Dataset(mesh) as d:
    xyz=np.stack([np.asarray(d[f"{q}Cell"][:],dtype=np.float64) for q in "xyz"],axis=1)
    neighbors=np.asarray(d["cellsOnCell"][:],dtype=int)-1
    count=np.asarray(d["nEdgesOnCell"][:],dtype=int)
    area=np.asarray(d["areaCell"][:],dtype=float)
    mesh_radius=float(d.getncattr("sphere_radius"))
    radius=6371229.0  # physical Earth-radius scaling used by init_atmosphere
    xyz=xyz*(radius/mesh_radius)
rng=np.random.default_rng(624)
ids=np.unique(np.r_[rng.choice(len(xyz),min(10000,len(xyz)),replace=False),np.where(count!=6)[0],
    np.argsort(area)[:100],np.argsort(area)[-100:],np.argsort(xyz[:,2])[:100],np.argsort(xyz[:,2])[-100:]])
stats={"mesh":mesh.name,"mesh_cells":len(xyz),"sample":len(ids),"radius":radius,"original_mesh_radius":mesh_radius,"source_sha":sha,
       "max_condition_raw":0.,"max_condition_normalized":0.,"max_moment_error":0.,"max_oracle_error":0.,
       "max_atm_shared_difference":0.,"max_normalized_moment_error":0.,"max_geometry_distance_relative_error":0.}
for i in ids:
    idx=np.r_[i,neighbors[i,:count[i]]]; assert np.all(idx>=0)
    points=np.asfortranarray(xyz[idx].T/radius); xy=np.empty((2,len(idx)),order="F")
    lib.coordinates(len(idx),points.ctypes.data,C.byref(C.c_double(radius)),xy.ctypes.data)
    x,y=xy; h=np.sqrt(np.mean(x[1:]**2+y[1:]**2))
    X=np.stack([np.ones(len(idx)),x,y,x*x,x*y,y*y],axis=1)
    s=np.array([1,h,h,h*h,h*h,h*h]); Z=X/s
    B,A=fit(X); scaled=B*s[:,None]; atm=A*s[:,None]; new,_=fit(Z)
    oracle=np.linalg.pinv(Z)
    expected=np.arctan2(np.linalg.norm(np.cross(points[:,0],points[:,1:].T),axis=1),points[:,0]@points[:,1:])*radius
    vals={"max_condition_raw":np.linalg.cond(X),"max_condition_normalized":np.linalg.cond(Z),
          "max_moment_error":np.max(np.abs(scaled@Z-np.eye(6))),
          "max_oracle_error":np.max(np.abs(scaled-oracle)),
          "max_atm_shared_difference":np.max(np.abs(atm-scaled)),
          "max_normalized_moment_error":np.max(np.abs(new@Z-np.eye(6))),
          "max_geometry_distance_relative_error":np.max(np.abs(np.hypot(x[1:],y[1:])/expected-1))}
    for k,v in vals.items():
        assert np.isfinite(v),(i,k,v)
        stats[k]=max(stats[k],float(v))
print(json.dumps(stats,indent=2))
pathlib.Path("transport-fit-results.json").write_text(json.dumps(stats,indent=2)+"\n")
assert stats["max_moment_error"]<1e-8 and stats["max_oracle_error"]<1e-8, "materiality screening gate"
