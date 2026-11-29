"""Exact native sorter permutation and RNG equivalence, including realistic controls."""
import pathlib, subprocess, sys, json, ctypes as C, time
import numpy as np
src=pathlib.Path(sys.argv[1])
sha="f34984b2c89353cf31c235b08d3b4acd96b37bb3"
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
s=(src/"src/framework/mpas_sort.F").read_text()
start=s.index("   subroutine mpas_quicksort_2dint(")
end=s.index("\n",s.index("   end subroutine mpas_quicksort_2dint",start))
old=s[start:end].replace("call mpas_log_write('Quicksort exhausted its stack.', MPAS_LOG_ERR)","error stop 'Quicksort stack'")
new=old.replace("      if (nArray < 1) return", """      if (nArray < 1) return
      ! With equal keys every partition advances s to r, so all interior
      ! swaps are self-swaps. Retain the original pivot swaps and RNG draws.
      if (all(array(1,:) == array(1,1))) then
         do r = nArray, min(2,nArray), -1
            call random_number(rnd)
            pivot = 1 + int(rnd * real(r-1))
            temp(:) = array(:,pivot)
            array(:,pivot) = array(:,r)
            array(:,r) = temp(:)
         end do
         return
      end if""")
assert new!=old
# Third design: preserve one original quicksort control flow and all pivot/RNG operations.
start_loop=old.index("         s = l\n")
end_loop=old.index("\n         temp(:) = array(:,s)",start_loop)
inner=old[start_loop:end_loop].rstrip("\n")
integrated=old.replace("      real :: rnd", "      real :: rnd\n      logical :: all_equal")
integrated=integrated.replace("      if (nArray < 1) return","      if (nArray < 1) return\n\n      all_equal = all(array(1,:) == array(1,1))")
integrated=integrated.replace(inner,"         ! Equal keys would advance s to r with only self-swaps.\n         if (all_equal) then\n            s = r\n         else\n"+"\n".join("   "+line for line in inner.splitlines())+"\n         end if")
assert integrated!=old and integrated.count("call random_number(rnd)")==1
import difflib
pathlib.Path("mp15-integrated.diff").write_text("".join(difflib.unified_diff(old.splitlines(True),integrated.splitlines(True),fromfile="baseline",tofile="integrated")))

def module(name,body):
    return f"""module {name}
use iso_c_binding
implicit none
contains
{body}
subroutine run_{name}(n,a,seed,state,k) bind(C)
integer(c_int),value:: n,seed,k
integer(c_int),intent(inout):: a(2,n)
integer(c_int),intent(out):: state(k)
integer:: ns,i
integer,allocatable:: b(:)
call random_seed(size=ns)
if(ns>k) stop 2
allocate(b(ns))
b=[(seed+i,i=1,ns)]
call random_seed(put=b)
call mpas_quicksort_2dint(n,a)
call random_seed(get=b)
state=0
state(:ns)=b
end subroutine
end module
"""
pathlib.Path("native_sort.f90").write_text(module("old",old)+module("new",new)+module("integrated",integrated))
subprocess.run(["gfortran","-O3",*sys.argv[2:],"-fcheck=all","-ffree-line-length-none","-shared","-fPIC","native_sort.f90","-o","native_sort.so"],check=True)
lib=C.CDLL(str(pathlib.Path("native_sort.so").resolve()))
for f in [lib.run_old,lib.run_new,lib.run_integrated]:
    f.argtypes=[C.c_int,C.c_void_p,C.c_int,C.c_void_p,C.c_int]
    f.restype=None
rng=np.random.default_rng(1515)
rows=[]
for n in (0,1,2,3,17,640,2560,10240,40960,81920):
    for pattern in ("equal","two_keys","random","ascending","descending"):
        if n>=40960 and pattern=="two_keys":continue
        if pattern=="equal":keys=np.zeros(n,dtype=np.int32)
        elif pattern=="two_keys":keys=rng.integers(0,2,size=n,dtype=np.int32)
        elif pattern=="ascending":keys=np.arange(n,dtype=np.int32)
        elif pattern=="descending":keys=np.arange(n,0,-1,dtype=np.int32)
        else:keys=rng.permutation(n).astype(np.int32)
        a=np.asfortranarray(np.stack((keys,np.arange(n,dtype=np.int32))))
        timings=[[],[],[]]
        for seed in (25,77,12345):
            outputs=[None,None,None];states=[None,None,None]
            for j in (0,1,2,2,1,0):
                x=a.copy(order="F");st=np.zeros(128,dtype=np.int32)
                t=time.perf_counter()
                (lib.run_old,lib.run_new,lib.run_integrated)[j](n,x.ctypes.data,seed,st.ctypes.data,len(st))
                timings[j].append(time.perf_counter()-t)
                outputs[j]=x;states[j]=st
            assert all(np.array_equal(outputs[0],x) for x in outputs[1:]),(n,pattern,seed,"permutation")
            assert all(np.array_equal(states[0],x) for x in states[1:]),(n,pattern,seed,"rng")
            assert np.all(np.diff(outputs[0][0])>=0),(n,pattern,seed,"sort")
            assert np.array_equal(np.sort(outputs[0][1]),np.arange(n)),(n,pattern,seed,"payload")
        med=[float(np.median(x)) for x in timings]
        rows.append(dict(n=n,pattern=pattern,seconds=med,independent_speedup=med[0]/med[1],integrated_speedup=med[0]/med[2],integrated_vs_independent=med[1]/med[2],permutation_equal=True,rng_equal=True))
print(json.dumps(rows,indent=2))
pathlib.Path("mp15-integrated-results.json").write_text(json.dumps(rows,indent=2))
