"""Screen original shared MPI reduction routines, using real MPI and minimal wrappers."""
import pathlib, subprocess, sys, json, os
src=pathlib.Path(sys.argv[1]); sha="f34984b2c89353cf31c235b08d3b4acd96b37bb3"
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
lines=(src/"src/framework/mpas_dmpar.F").read_text().splitlines()
def take(a,b,name):
    assert name in lines[a-1]
    return "\n".join(lines[a-1:b])
minloc=take(1080,1104,"subroutine mpas_dmpar_minloc_real")
assert "threadNum = mpas_threading_get_thread_num()" not in minloc
maxloc=take(1156,1182,"subroutine mpas_dmpar_maxloc_real")
attrs=take(1207,1230,"subroutine mpas_dmpar_minattributes_real")
fixed=minloc.replace("mpas_dmpar_minloc_real","fixed_minloc_real").replace("      if ( threadNum == 0 ) then","      threadNum = mpas_threading_get_thread_num()\n      if ( threadNum == 0 ) then")
body="""module extracted_reductions
use mpi
use omp_lib
implicit none
integer,parameter :: RKIND=selected_real_kind(12), MPI_2REALKIND=MPI_2DOUBLE_PRECISION, IO_NODE=0
type dm_info
 integer :: comm,my_proc_id
end type
contains
integer function mpas_threading_get_thread_num()
 mpas_threading_get_thread_num=omp_get_thread_num()
end function
"""+minloc+"\n"+maxloc+"\n"+attrs+"\n"+fixed+"""
end module
program test
use extracted_reductions
implicit none
type(dm_info) :: d
integer :: ierr,n,which,proc,ok
real(RKIND) :: local,rmin,values(2),out(2)
character(32) :: arg
call MPI_Init(ierr)
d%comm=MPI_COMM_WORLD
call MPI_Comm_rank(d%comm,d%my_proc_id,ierr)
call MPI_Comm_size(d%comm,n,ierr)
if(n/=2) stop 1
call get_command_argument(1,arg)
local=real(2-d%my_proc_id,RKIND)
proc=-999
rmin=-999
select case(trim(arg))
case('old')
 call mpas_dmpar_minloc_real(d,local,rmin,proc)
case('fixed')
 call fixed_minloc_real(d,local,rmin,proc)
case('max')
 call mpas_dmpar_maxloc_real(d,local,rmin,proc)
case('attrs')
 if(d%my_proc_id==0) then
  values=[1.0_RKIND,9.0_RKIND]
 else
  values=[9.0_RKIND,1.0_RKIND]
 endif
 call mpas_dmpar_minattributes_real(d,1.0_RKIND,values,out)
 if(d%my_proc_id==0) write(*,*) 'ATTRIBUTES',out
 call MPI_Finalize(ierr)
 stop
end select
ok=0
if(trim(arg)=='max') then
 if(rmin==2.and.proc==0) ok=1
else
 if(rmin==1.and.proc==1) ok=1
endif
write(*,*) 'RESULT',d%my_proc_id,rmin,proc,ok
call MPI_Finalize(ierr)
if(ok/=1) stop 2
end program
"""
pathlib.Path("reduction_probe.F90").write_text(body)
results=[]
for label,flags in [("normal_O0",["-O0"]),("normal_O2",["-O2"]),("poisoned_debug",["-O0","-finit-integer=-12345"])]:
    exe="./reduction_"+label
    p=subprocess.run(["mpifort","-cpp","-D_MPI","-fopenmp","-ffree-line-length-none","-Wall","-Wextra","-Wuninitialized",*flags,"reduction_probe.F90","-o",exe],capture_output=True,text=True)
    print(label,p.stdout,p.stderr); p.check_returncode()
    for case in ("old","fixed","max","attrs"):
        try:
            r=subprocess.run(["mpirun","--oversubscribe","-n","2",exe,case],capture_output=True,text=True,timeout=8)
            row=dict(build=label,case=case,returncode=r.returncode,output=r.stdout+r.stderr)
        except subprocess.TimeoutExpired:
            row=dict(build=label,case=case,returncode=None,output="timeout")
        print(json.dumps(row)); results.append(row)
pathlib.Path("mpi-reduction-results.json").write_text(json.dumps(results,indent=2))
assert all(r["returncode"]==0 for r in results if r["case"] in ("fixed","max"))
assert any(r["returncode"]!=0 for r in results if r["case"]=="old" and r["build"]=="poisoned_debug")
