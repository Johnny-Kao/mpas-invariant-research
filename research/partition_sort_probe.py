"""Released MPAS partition grouping + downstream cell-ID sort, actual mesh partitions."""
import pathlib, subprocess, sys, json, ctypes as ct, time
import netCDF4
import numpy as np
import pymetis
src=pathlib.Path(sys.argv[1]); mesh=pathlib.Path(sys.argv[2])
sha="f34984b2c89353cf31c235b08d3b4acd96b37bb3"
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
l=(src/"src/framework/mpas_sort.F").read_text().splitlines()
assert "subroutine mpas_quicksort_2dint" in l[270]
assert "subroutine mpas_quicksort_1dint" in l[120]
routines="\n".join(l[120:183]+l[270:333]).replace("call mpas_log_write('Quicksort exhausted its stack.', MPAS_LOG_ERR)","error stop 'Quicksort exhausted stack'")
program="""module extracted_sort
use iso_c_binding
implicit none
contains
"""+routines+"""
subroutine run_group(n,block,ids,output,skip_group) bind(C)
integer(c_int),value:: n,skip_group
integer(c_int),intent(in):: block(n),ids(n)
integer(c_int),intent(out):: output(n)
integer:: pairs(2,n)
! Same group input and copy-back as the released decomposition.
pairs(1,:)=block
pairs(2,:)=ids
if(skip_group==0) then
 call mpas_quicksort_2dint(n,pairs)
 output=pairs(2,:)
else
 output=ids
endif
end subroutine
subroutine run_final(n,ids) bind(C)
integer(c_int),value:: n
integer(c_int),intent(inout):: ids(n)
call mpas_quicksort_1dint(n,ids)
end subroutine
end module
"""
pathlib.Path("sort_probe.f90").write_text(program)
subprocess.run(["gfortran","-O3","-fPIC","-shared","-ffree-line-length-none","sort_probe.f90","-o","sort_probe.so"],check=True)
lib=ct.CDLL(str(pathlib.Path("sort_probe.so").resolve()))
lib.run_group.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_void_p,ct.c_int]
lib.run_group.restype=None
lib.run_final.argtypes=[ct.c_int,ct.c_void_p];lib.run_final.restype=None
with netCDF4.Dataset(mesh) as d:
    conn=np.asarray(d["cellsOnCell"][:],dtype=np.int32)-1
    count=np.asarray(d["nEdgesOnCell"][:],dtype=np.int32)
adj=[list(map(int,conn[i,:count[i]])) for i in range(len(conn))]
res={"mesh":mesh.name,"mesh_cells":len(conn),"source_sha":sha,"scope":"native extracted grouping and subsequent ID sort; METIS partitions; one block per rank; no MPI/full-model initialization timing","cases":[]}
for ranks in (4,16,64):
    partition=pymetis.part_graph(ranks,adjacency=adj)
    groups=np.asarray(partition.vertex_part if hasattr(partition,"vertex_part") else partition[1])
    sizes=np.bincount(groups,minlength=ranks)
    # Largest and median actual block, not a fabricated constant-ID array.
    for rank in sorted(set([int(np.argmax(sizes)),int(np.argsort(sizes)[len(sizes)//2])])):
        ids=np.ascontiguousarray(np.flatnonzero(groups==rank)+1,dtype=np.int32)
        block=np.full(len(ids),rank,dtype=np.int32)
        output=np.empty_like(ids)
        samples=[[],[]]; total=[[],[]]
        for trial in range(3):
            for skip in ((0,1,1,0) if trial%2==0 else (1,0,0,1)):
                t=time.perf_counter()
                lib.run_group(len(ids),block.ctypes.data,ids.ctypes.data,output.ctypes.data,skip)
                g=time.perf_counter()-t
                lib.run_final(len(ids),output.ctypes.data)
                t2=time.perf_counter()-t
                assert np.array_equal(output,ids)
                samples[skip].append(g);total[skip].append(t2)
        med=[float(np.median(s)) for s in samples]
        end=[float(np.median(s)) for s in total]
        res["cases"].append({"ranks":ranks,"block":rank,"local_cells":len(ids),"group_median_s":med,"group_speedup":med[0]/med[1],"group_plus_final_median_s":end,"group_plus_final_speedup":end[0]/end[1],"canonical_cell_ids_equal":True,"raw_group_samples":samples,"raw_combined_samples":total})
print(json.dumps(res,indent=2))
pathlib.Path("partition-sort-results.json").write_text(json.dumps(res,indent=2)+"\n")
