"""Native shared block mapping invariant, released implementation, exhaustive small configurations."""
import pathlib, subprocess, sys, json, ctypes as ct
src=pathlib.Path(sys.argv[1]).resolve()
sha="f34984b2c89353cf31c235b08d3b4acd96b37bb3"
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
l=(src/"src/framework/mpas_block_decomp.F").read_text().splitlines()
assert "subroutine mpas_get_blocks_per_proc" in l[782]
assert "subroutine mpas_get_local_block_id" in l[832]
assert "subroutine mpas_get_owning_proc" in l[869]
parts="\n".join(l[782:820]+l[832:858]+l[869:894])
# Extract by matching exact terminating line (avoid adjacent comments or incomplete routine).
parts=[]
for start,name in [(782,"mpas_get_blocks_per_proc"),(832,"mpas_get_local_block_id"),(869,"mpas_get_owning_proc")]:
 end=next(i for i in range(start,len(l)) if l[i].strip().lower().startswith("end subroutine "+name))
 parts.append("\n".join(l[start:end+1]))
original="\n".join(parts)
candidate=original.replace("if(global_block_number > even_blocks) then","if(global_block_number >= even_blocks) then").replace("if(dminfo % my_proc_id < dminfo % total_blocks) then","if(proc_number < dminfo % total_blocks) then")
assert original!=candidate
def module(name,code):
 return f"""module {name}
use iso_c_binding
implicit none
type dm_info
 integer:: total_blocks,nProcs,my_proc_id
 logical:: explicitDecomp=.false.
 integer,allocatable:: block_local_id_list(:),block_proc_list(:)
end type
contains
{code}
subroutine map_{name}(nb,np,rank,counts,owners,locals) bind(C)
integer(c_int),value:: nb,np,rank
integer(c_int),intent(out):: counts(np),owners(nb),locals(nb)
type(dm_info):: dm
integer:: i
dm%total_blocks=nb
dm%nProcs=np
dm%my_proc_id=rank
do i=0,np-1
 call mpas_get_blocks_per_proc(dm,i,counts(i+1))
enddo
do i=0,nb-1
 call mpas_get_owning_proc(dm,i,owners(i+1))
 call mpas_get_local_block_id(dm,i,locals(i+1))
enddo
end subroutine
end module
"""
pathlib.Path("mapping.f90").write_text(module("baseline",original)+module("candidate",candidate))
subprocess.run(["gfortran","-O2","-fcheck=all","-ffree-line-length-none","-shared","-fPIC","mapping.f90","-o","mapping.so"],check=True)
lib=ct.CDLL(str(pathlib.Path("mapping.so").resolve()))
def run(fn,nb,np,rank):
 counts=(ct.c_int*np)();owners=(ct.c_int*nb)();locals=(ct.c_int*nb)()
 fn.argtypes=[ct.c_int]*3+[ct.POINTER(ct.c_int)]*3
 fn.restype=None
 fn(nb,np,rank,counts,owners,locals)
 return list(counts),list(owners),list(locals)
def expected(nb,np):
 q,r=divmod(nb,np)
 # Documented policy: consecutive q blocks per rank, remaining blocks one each to first r ranks.
 counts=[q+int(i<r) for i in range(np)]
 owners=[p for p in range(np) for _ in range(q)]+list(range(r))
 locals=list(range(q))*np+[q]*r
 return counts,owners,locals
summary={"source_sha":sha,"cases":0,"baseline_bad_local_mapping":0,"baseline_bad_count":0,"candidate_failures":0,"examples":[]}
for np in range(1,33):
 for nb in range(1,129):
  for rank in sorted({0,np-1}):
   exp=expected(nb,np)
   b=run(lib.map_baseline,nb,np,rank)
   c=run(lib.map_candidate,nb,np,rank)
   summary["cases"]+=1
   summary["baseline_bad_local_mapping"]+=int(b[1:]!=exp[1:])
   summary["baseline_bad_count"]+=int(b[0]!=exp[0])
   summary["candidate_failures"]+=int(c!=exp)
   if (nb,np,rank) in [(3,2,0),(5,2,0),(7,3,0),(2,4,0),(2,4,3),(4,4,0),(8,4,0)]:
    summary["examples"].append({"blocks":nb,"ranks":np,"query_from_rank":rank,"expected":exp,"baseline":b,"candidate":c})
print(json.dumps(summary,indent=2))
pathlib.Path("block-mapping-results.json").write_text(json.dumps(summary,indent=2)+"\n")
assert summary["baseline_bad_local_mapping"]>0 and summary["baseline_bad_count"]>0
assert summary["candidate_failures"]==0
