"""Native MPAS pressure-layer average invariant and minimal weight correction probe."""
import pathlib, subprocess, sys, json
src=pathlib.Path(sys.argv[1]).resolve()
sha="f34984b2c89353cf31c235b08d3b4acd96b37bb3"
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
p=src/"src/core_atmosphere/diagnostics/mpas_isobaric_diagnostics.F"
l=p.read_text().splitlines()
a=next(i for i,s in enumerate(l) if s.strip().lower().startswith("subroutine compute_layer_mean("))
b=next(i for i in range(a+1,len(l)) if "end subroutine compute_layer_mean" in l[i].lower())
orig="\n".join(l[a:b+1])
# Logging dependency is not reached by valid ascending-pressure profiles.
orig="\n".join("           error stop 'descending pressure'" if s.lstrip().startswith("call mpas_log_write") else s for s in orig.splitlines())
fixed=orig.replace("compute_layer_mean","compute_layer_mean_fixed")
old_m="wbot_m = (p_bot - press_in(iCell,k)) / (press_in(iCell,k+1) - press_in(iCell,k))"
old_p="wbot_p = (press_in(iCell,k+1) - p_bot) / (press_in(iCell,k+1) - press_in(iCell,k))"
assert old_m in fixed and old_p in fixed
fixed=fixed.replace(old_m,old_p.replace("wbot_p","wbot_m")).replace(old_p,old_m.replace("wbot_m","wbot_p"))
program="""module layer_probe
use iso_c_binding
implicit none
integer,parameter :: RKIND=c_double
contains
"""+orig+"\n"+fixed+"""
subroutine eval(ncol,nlev,p1,p2,pressure,field,baseline,candidate) bind(C)
integer(c_int),value :: ncol,nlev
real(c_double),value :: p1,p2
real(c_double),intent(in) :: pressure(ncol,nlev),field(ncol,nlev)
real(c_double),intent(out) :: baseline(ncol),candidate(ncol)
call compute_layer_mean(baseline,p1,p2,field,pressure)
call compute_layer_mean_fixed(candidate,p1,p2,field,pressure)
end subroutine
end module
"""
pathlib.Path("layer_probe.f90").write_text(program)
subprocess.run(["gfortran","-O2","-fcheck=all","-ffpe-trap=invalid,zero,overflow","-shared","-fPIC","layer_probe.f90","-o","layer_probe.so"],check=True)
import ctypes as C
import numpy as np
lib=C.CDLL(str(pathlib.Path("layer_probe.so").resolve()))
lib.eval.argtypes=[C.c_int,C.c_int,C.c_double,C.c_double]+[C.c_void_p]*4
lib.eval.restype=None
def run(p,t,top=30000.,bot=50000.):
    p=np.asfortranarray(p,dtype=float);t=np.asfortranarray(t,dtype=float)
    n,m=p.shape
    orig=np.empty(n);new=np.empty(n)
    lib.eval(n,m,top,bot,*(a.ctypes.data for a in (p,t,orig,new)))
    expected=[]
    for x,y in zip(p,t):
        # Analytic integral of the piecewise-linear profile, independently clipped per interval.
        knots=np.r_[top,x[(x>top)&(x<bot)],bot]
        v=np.interp(knots,x,y)
        expected.append(np.sum(np.diff(knots)*(v[:-1]+v[1:])*0.5)/(bot-top))
    return orig,new,np.asarray(expected)
rng=np.random.default_rng(20261128)
# Physically plausible manufactured hydrostatic temperature profiles (not forecast output).
# Fixed 300–500 hPa diagnostic and a range of ordinary vertical level spacings.
n=40962
p=np.linspace(15000.,95000.,35)[None,:]+rng.uniform(-900.,900.,(n,1))
t=250.+(p-40000.)*rng.uniform(0.0005,0.0012,(n,1))
b,f,e=run(p,t)
const=run(p,np.full_like(t,250.))
# Same layer and multi-layer cases; use the actual 300–500 hPa bounds for both.
p2=np.array([[10000.,25000.,55000.,80000.],[10000.,32000.,48000.,80000.]])
t2=250+(p2-40000)*0.001
b2,f2,e2=run(p2,t2)
res={"source":sha,"columns":n,"max_baseline_error_K":float(np.max(abs(b-e))),
     "median_baseline_abs_error_K":float(np.median(abs(b-e))),
     "max_candidate_error_K":float(np.max(abs(f-e))),
     "constant_field_max_baseline_error_K":float(np.max(abs(const[0]-const[2]))),
     "constant_field_max_candidate_error_K":float(np.max(abs(const[1]-const[2]))),
     "same_and_multiple_layer_cases":[{"expected":float(x),"baseline":float(y),"candidate":float(z)} for x,y,z in zip(e2,b2,f2)]}
print(json.dumps(res,indent=2))
pathlib.Path("layer-results.json").write_text(json.dumps(res,indent=2)+"\n")
assert res["max_baseline_error_K"]>0.01
assert max(res["max_candidate_error_K"],np.max(abs(f2-e2)))<1e-10
assert res["constant_field_max_baseline_error_K"]<1e-10
