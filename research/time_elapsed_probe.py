"""Probe the released MPAS time getter with its original bundled ESMF library."""
import pathlib, subprocess, sys, json
src=pathlib.Path(sys.argv[1]).resolve()
sha="f34984b2c89353cf31c235b08d3b4acd96b37bb3"
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
lib=src/"src/external/esmf_time_f90"
subprocess.run(["make","-j2","FC=gfortran","FFLAGS=-O2 -ffree-line-length-none -fallow-argument-mismatch","CPPFLAGS=-DHIDE_MPI=1"],cwd=lib,check=True)
p=src/"src/framework/mpas_timekeeping.F"
l=p.read_text().splitlines()
assert "subroutine mpas_get_timeInterval" in l[1593]
assert "end subroutine mpas_get_timeInterval" in l[1723]
getter="\n".join(l[1593:1724])
# Preserve actual active getter; supply only minimal types and logging dependency.
getter="\n".join("            error stop 'invalid interval'" if line.lstrip().startswith("call mpas_log_write(") else line for line in getter.splitlines())
getter=getter.replace("            error stop 'invalid interval'\n                 'months and years without a startTimeIn argument.', MPAS_LOG_ERR)","            error stop 'invalid interval'")
# Match caller's exact released expression.
core=(src/"src/core_atmosphere/mpas_atm_core.F").read_text().splitlines()
assert "call mpas_get_timeInterval(interval=xtimeTime" in core[1027]
assert "xtime_s = (s + s_n / s_d)" in core[1028]
caller="\n".join(core[1027:1029])
program="""module extracted_timekeeping
use ESMF
implicit none
integer,parameter :: RKIND=selected_real_kind(12), R8KIND=selected_real_kind(12), I8KIND=selected_int_kind(18), StrKIND=512
type MPAS_Time_type
 type(ESMF_Time) :: t
end type
type MPAS_TimeInterval_type
 type(ESMF_TimeInterval) :: ti
end type
contains
"""+getter+"""
end module
program test
use extracted_timekeeping
implicit none
type(MPAS_TimeInterval_type) :: xtimeTime
type(ESMF_Time) :: start,now
integer :: s,s_n,s_d,ierr,i
integer,dimension(7) :: sec=[0,0,720,86399,86400,87120,172800]
integer,dimension(7) :: numer=[0,1,0,1,0,0,0]
integer,dimension(7) :: denom=[1,2,1,2,1,1,1]
real(RKIND) :: xtime_s,correct
call ESMF_Initialize(defaultCalendar=ESMF_CALKIND_GREGORIAN)
call ESMF_TimeSet(start,YY=2026,MM=1,DD=1,H=0,M=0,S=0)
do i=1,size(sec)
 call ESMF_TimeIntervalSet(xtimeTime%ti,S=sec(i),Sn=numer(i),Sd=denom(i),rc=ierr)
 if(ierr/=ESMF_SUCCESS) stop 1
 now=start+xtimeTime%ti
 xtimeTime%ti=now-start
 """+caller+"""
 call mpas_get_timeInterval(xtimeTime,dt=correct,ierr=ierr)
 write(*,'(a,f16.6,1x,f16.6,1x,f16.6)') 'CASE ',real(sec(i),RKIND)+real(numer(i),RKIND)/denom(i),xtime_s,correct
enddo
call ESMF_Finalize()
end program
"""
pathlib.Path("time_probe.F90").write_text(program)
subprocess.run(["gfortran","-cpp","-O2","-ffree-line-length-none","-fcheck=all","-I"+str(lib),"time_probe.F90",str(lib/"libesmf_time.a"),"-o","time_probe"],check=True)
out=subprocess.check_output(["./time_probe"],text=True)
print(out)
rows=[]
for line in out.splitlines():
    if line.startswith("CASE "):
        expected,old,new=map(float,line.split()[1:])
        rows.append({"expected":expected,"released_caller":old,"dt_accessor":new})
assert len(rows)==7
assert all(row["expected"]==row["dt_accessor"] for row in rows)
assert any(row["expected"]!=row["released_caller"] for row in rows)
pathlib.Path("time-results.json").write_text(json.dumps(rows,indent=2)+"\n")
