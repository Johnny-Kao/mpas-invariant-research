"""Probe shared calendar-based stream file time calculation, original ESMF operators."""
import pathlib, subprocess, sys, json
src=pathlib.Path(sys.argv[1]).resolve()
sha="f34984b2c89353cf31c235b08d3b4acd96b37bb3"
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
lib=src/"src/external/esmf_time_f90"
subprocess.run(["make","-j2","FC=gfortran","FFLAGS=-O2 -ffree-line-length-none -fallow-argument-mismatch","CPPFLAGS=-DHIDE_MPI=1"],cwd=lib,check=True)
l=(src/"src/framework/mpas_timekeeping.F").read_text().splitlines()
assert "subroutine mpas_interval_division" in l[1848]
division="\n".join(l[1848:1932])
division=division.replace("MPAS_TimeInterval_type","ESMF_TimeInterval").replace("MPAS_Time_type","ESMF_Time")
division=division.replace("call mpas_set_timeInterval(zero, S=0)","call ESMF_TimeIntervalSet(zero,S=0)")
division=division.replace("call mpas_log_write('mpas_interval_division: Attempting to divide by zero.', MPAS_LOG_WARN)","error stop 'zero denominator'")
l=(src/"src/framework/mpas_stream_manager.F").read_text().splitlines()
assert "if ( when >= ref_time ) then" in l[4161]
assert "call mpas_interval_division" in l[4178]
caller="\n".join(l[4161:4168]+[l[4178]]+l[4182:4195])
caller=caller.replace("call mpas_set_timeInterval(zeroIntv, s=0)","call ESMF_TimeIntervalSet(zeroIntv,S=0)")
program="""module extracted_calendar
use ESMF
implicit none
integer,parameter :: I8KIND=selected_int_kind(18)
contains
"""+division+"""
subroutine stream_date(ref_time,when,filename_interval,filetime)
type(ESMF_Time),intent(in):: ref_time,when
type(ESMF_TimeInterval),intent(in):: filename_interval
type(ESMF_Time),intent(out):: filetime
type(ESMF_TimeInterval):: intv,rem,zeroIntv
integer(I8KIND):: nrecs
integer:: direction
"""+caller+"""
end subroutine
end module
program test
use extracted_calendar
implicit none
type(ESMF_Time):: ref_time,when,filetime
type(ESMF_TimeInterval):: filename_interval
integer:: y,m,d,i,ry,rm,rd
integer,dimension(9):: months=[1,1,2,2,3,3,4,4,5],days=[1,29,1,28,1,15,1,30,1]
call ESMF_Initialize(defaultCalendar=ESMF_CALKIND_GREGORIAN)
call ESMF_TimeSet(ref_time,YY=2025,MM=3,DD=1,H=0,M=0,S=0)
call ESMF_TimeIntervalSet(filename_interval,MM=1)
do i=1,size(months)
 call ESMF_TimeSet(when,YY=2025,MM=months(i),DD=days(i),H=0,M=0,S=0)
 call stream_date(ref_time,when,filename_interval,filetime)
 call ESMF_TimeGet(filetime,YY=y,MM=m,DD=d)
 write(*,'(a,5(1x,i0))') 'CASE',months(i),days(i),y,m,d
enddo
call ESMF_Finalize()
end program
"""
pathlib.Path("calendar_probe.F90").write_text(program)
subprocess.run(["gfortran","-cpp","-O2","-ffree-line-length-none","-fcheck=all","-I"+str(lib),"calendar_probe.F90",str(lib/"libesmf_time.a"),"-o","calendar_probe"],check=True)
out=subprocess.check_output(["./calendar_probe"],text=True)
print(out)
rows=[]
for line in out.splitlines():
    if line.startswith("CASE "):
        month,day,y,m,d=map(int,line.split()[1:])
        rows.append({"requested":f"2025-{month:02}-{day:02}","expected":f"2025-{month:02}-01","actual":f"{y:04}-{m:02}-{d:02}"})
assert len(rows)==9
print(json.dumps(rows,indent=2))
pathlib.Path("calendar-results.json").write_text(json.dumps(rows,indent=2)+"\n")
assert all(r["expected"]==r["actual"] for r in rows if r["requested"]>="2025-03-01"), "forward control failed"
assert any(r["expected"]!=r["actual"] for r in rows), "hypothesis not reproduced"
