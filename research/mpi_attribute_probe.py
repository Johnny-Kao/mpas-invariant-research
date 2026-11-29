"""Native MPI attribute tuple invariant and source-wide call-site census."""
import pathlib, subprocess, sys, re, json
src=pathlib.Path(sys.argv[1]).resolve()
sha="f34984b2c89353cf31c235b08d3b4acd96b37bb3"
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
path=src/"src/framework/mpas_dmpar.F"
l=path.read_text().splitlines()
assert "subroutine mpas_dmpar_minattributes_real" in l[1206]
assert "subroutine mpas_dmpar_maxattributes_real" in l[1254]
routines="\n".join(l[1206:1230]+l[1254:1278])
program="""module extracted_reduction
use mpi_f08
implicit none
integer,parameter :: RKIND=kind(1d0)
type(MPI_Datatype),parameter :: MPI_2REALKIND=MPI_2DOUBLE_PRECISION
type dm_info
type(MPI_Comm):: comm
end type
contains
"""+routines+"""
end module
program test
use extracted_reduction
implicit none
type(dm_info):: dm
integer:: rank,nprocs,ierr
real(RKIND):: score,attrs(3),lo(3),hi(3)
call MPI_Init(ierr)
dm%comm=MPI_COMM_WORLD
call MPI_Comm_rank(dm%comm,rank,ierr)
call MPI_Comm_size(dm%comm,nprocs,ierr)
if(nprocs/=2) stop 1
if(rank==0) then
 attrs=[10d0,90d0,4d0]
else
 attrs=[80d0,20d0,9d0]
endif
score=5d0
call mpas_dmpar_minattributes_real(dm,score,attrs,lo)
call mpas_dmpar_maxattributes_real(dm,score,attrs,hi)
if(rank==0) write(*,'(a,3(1x,f8.2))') 'TIED_MIN',lo
if(rank==0) write(*,'(a,3(1x,f8.2))') 'TIED_MAX',hi
score=real(rank,RKIND)
call mpas_dmpar_minattributes_real(dm,score,attrs,lo)
call mpas_dmpar_maxattributes_real(dm,score,attrs,hi)
if(rank==0) write(*,'(a,3(1x,f8.2))') 'UNIQUE_MIN',lo
if(rank==0) write(*,'(a,3(1x,f8.2))') 'UNIQUE_MAX',hi
call MPI_Finalize(ierr)
end program
"""
pathlib.Path("reduce.F90").write_text(program)
subprocess.run(["mpifort","-O2","-cpp","-D_MPI","-ffree-line-length-none","reduce.F90","-o","reduce"],check=True)
out=subprocess.check_output(["mpirun","-np","2","./reduce"],text=True)
print(out)
rows={line.split()[0]:[float(x) for x in line.split()[1:]] for line in out.splitlines() if line.startswith(("TIED_","UNIQUE_"))}
assert rows["UNIQUE_MIN"]==[10.,90.,4.] and rows["UNIQUE_MAX"]==[80.,20.,9.]
assert rows["TIED_MIN"] not in ([10.,90.,4.],[80.,20.,9.])
assert rows["TIED_MAX"] not in ([10.,90.,4.],[80.,20.,9.])
hits=[]
for p in src.rglob("*"):
 if p.is_file() and p.suffix.lower() in (".f",".f90",".f95",".inc"):
  for i,line in enumerate(p.read_text(errors="replace").splitlines(),1):
   if re.search(r"\bcall\s+mpas_dmpar_(?:min|max)attributes_real\b",line,re.I) and not line.lstrip().startswith("!"):
    hits.append(f"{p.relative_to(src)}:{i}: {line.strip()}")
print("Production call sites:",hits)
pathlib.Path("mpi-attribute-results.json").write_text(json.dumps({"source_sha":sha,"results":rows,"call_sites":hits},indent=2))
