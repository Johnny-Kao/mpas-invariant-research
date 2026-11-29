"""MP-15 released-source native framework and shallow-water A/B.
Run only in GC. Research instrumentation is identical in both variants.
"""
import os, subprocess as S, sys, time, re, json, shutil, hashlib
from pathlib import Path as P
import numpy as np
import netCDF4 as nc
import pymetis
root=P.cwd()
src=root/"upstream"
core=sys.argv[1]
precision=os.environ.get("MP15_PRECISION","single")
sha="80c92dfada0b9b33d74b7875f6c03be1c150cb68"
base="d6e518651223e7c0bd9228bf9b9fc0ec08c60d21"
assert S.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip()==sha
data=root/"mp15-data";data.mkdir(exist_ok=True)
res=root/"mp15-results";res.mkdir(exist_ok=True)
def cmd(args,cwd=src,env=None,log=None):
    if log:
        with open(log,"w") as f:
            result=S.run(args,cwd=cwd,env=env,stdout=f,stderr=S.STDOUT)
        if result.returncode:
            print(P(log).read_text(errors="replace")[-16000:],flush=True)
            result.check_returncode()
    else:S.run(args,cwd=cwd,env=env,check=True)
# Build environment from distro packages. Make expects a conventional prefix.
prefix=root/"deps"; (prefix/"lib").mkdir(parents=True,exist_ok=True);(prefix/"include").mkdir(exist_ok=True)
for package in ("libpnetcdf-dev","libnetcdff-dev","libnetcdf-dev"):
    for filename in S.check_output(["dpkg","-L",package],text=True).splitlines():
        f=P(filename)
        if f.is_file() and (f.name.endswith((".h",".mod",".inc")) or ".so" in f.name or f.name.endswith(".a")):
            dest=prefix/("lib" if ".so" in f.name or f.name.endswith(".a") else "include")/f.name
            if not dest.exists():dest.symlink_to(f)
env=os.environ.copy();env.update(PNETCDF=str(prefix),NETCDF=str(prefix),NETCDFF=str(prefix),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",OMPI_MCA_rmaps_base_oversubscribe="1")
# Actual mesh input. SW analytical case 5 scales unit-sphere coordinates itself.
for mesh_name in ("x1.40962","x4.163842"):
    if core=="sw" and mesh_name=="x4.163842" and precision!="double":continue
    tar=data/(mesh_name+".tar.gz")
    cmd(["curl","--fail","--location","--retry","2","--max-time","180","https://www2.mmm.ucar.edu/projects/mpas/atmosphere_meshes/"+tar.name,"-o",str(tar)],cwd=root)
    cmd(["tar","-xzf",str(tar),"-C",str(data)],cwd=root)
    orig=next(data.rglob(mesh_name+".grid.nc"))
    target=data/(mesh_name+"-input.nc")
    with nc.Dataset(orig) as a,nc.Dataset(target,"w",format="NETCDF3_64BIT_OFFSET") as b:
        b.setncatts({k:a.getncattr(k) for k in a.ncattrs()})
        for name,d in a.dimensions.items():b.createDimension(name,None if d.isunlimited() else len(d))
        for name,v in a.variables.items():
            if v.dtype.kind not in "ifSc":continue
            z=b.createVariable(name,v.dtype,v.dimensions)
            z[:]=v[:]
            z.setncatts({k:v.getncattr(k) for k in v.ncattrs() if k!="_FillValue"})
        conn=np.asarray(a["cellsOnCell"][:],dtype=int)-1
        counts=np.asarray(a["nEdgesOnCell"][:],dtype=int)
        adj=[list(map(int,conn[i,:counts[i]])) for i in range(len(conn))]
        if core=="sw":
            for name,n in (("nVertLevels",1),("nTracers",1),("Time",None)):
                if name not in b.dimensions:b.createDimension(name,n)
            fields={"u":("Time","nEdges","nVertLevels"),"h":("Time","nCells","nVertLevels"),"tracers":("Time","nCells","nVertLevels","nTracers"),"fEdge":("nEdges",),"fVertex":("nVertices",),"fCell":("nCells",),"h_s":("nCells",),"boundaryEdge":("nEdges","nVertLevels"),"boundaryVertex":("nVertices","nVertLevels"),"boundaryCell":("nCells","nVertLevels"),"u_src":("nEdges","nVertLevels")}
            for name,dims in fields.items():
                if name not in b.variables:
                    v=b.createVariable(name,"i4" if name.startswith("boundary") else "f8",dims)
                    v[tuple(slice(0,1) if d=="Time" else slice(None) for d in dims)]=0
    for blocks in (2,4,8):
        g=pymetis.part_graph(blocks,adjacency=adj)
        np.savetxt(data/(mesh_name+".part."+str(blocks)),np.asarray(g.vertex_part if hasattr(g,"vertex_part") else g[1]),fmt="%d")
# Exact staging source, baseline differs only in the selected sorter.
p=src/"src/framework/mpas_block_decomp.F"
original=p.read_text()
sortp=src/"src/framework/mpas_sort.F"
candidate_sort=sortp.read_text()
original_sort=S.check_output(["git","-C",str(src),"show",base+":src/framework/mpas_sort.F"],text=True)
assert S.check_output(["git","-C",str(src),"rev-list","--count",base+".."+sha],text=True).strip()=="2"
assert set(S.check_output(["git","-C",str(src),"diff","--name-only",base,sha],text=True).splitlines())=={"src/framework/mpas_sort.F","src/core_test/mpas_test_core_sorting.F"}
def once(s,old,new):
    assert s.count(old)==1,(old,s.count(old))
    return s.replace(old,new,1)
(res/"candidate.diff").write_text(S.check_output(["git","-C",str(src),"diff",base,sha],text=True))
# Audit actual decomposition timer and RNG state under a common deterministic seed.
def instrument(s):
    s=once(s,"      logical :: useScotch","      logical :: useScotch\n      integer(kind=8) :: mp15_t0, mp15_t1, mp15_rate\n      integer :: mp15_nseed\n      integer, allocatable :: mp15_seed(:)")
    s=once(s,"      no_blocks = .false.","      call random_seed(size=mp15_nseed)\n      allocate(mp15_seed(mp15_nseed))\n      mp15_seed = 17321\n      call random_seed(put=mp15_seed)\n      call system_clock(mp15_t0,mp15_rate)\n      no_blocks = .false.")
    s=once(s,"      call mpas_timer_stop('mpas_block_decomp_cells_for_proc')","       call system_clock(mp15_t1)\n       call random_seed(get=mp15_seed)\n       write(*,*) 'MP15_DECOMP', dminfo % my_proc_id, real(mp15_t1-mp15_t0,kind=8)/real(mp15_rate,kind=8)\n       write(*,*) 'MP15_RNG', dminfo % my_proc_id, mp15_seed\n       deallocate(mp15_seed)\n       call mpas_timer_stop('mpas_block_decomp_cells_for_proc')")
    return s
# Test-core snapshots compare complete local mesh IDs/connectivity including halo data.
if core=="test":
    q=src/"src/core_test/mpas_test_core.F";t=q.read_text()
    original_test_core=t
    t=once(t,"      type (block_type), pointer :: block\n","      type (block_type), pointer :: block\n      integer :: mp15_unit, mp15_i\n      integer, pointer :: mp15_n\n      integer, pointer :: mp15_ids(:), mp15_conn(:,:)\n      character(len=64) :: mp15_file, mp15_mode\n")
    marker="      maxThreads = mpas_threading_get_max_threads()"
    snap="""      write(mp15_file,'(a,i0,a)') 'topology.',domain % dminfo % my_proc_id,'.bin'
      open(newunit=mp15_unit,file=trim(mp15_file),access='stream',form='unformatted',status='replace')
      block => domain % blocklist
      do while(associated(block))
         write(mp15_unit) block % blockID, block % localBlockID
         do mp15_i=1,3
            select case(mp15_i)
            case(1)
               call mpas_pool_get_array(block % allFields,'indexToCellID',mp15_ids)
            case(2)
               call mpas_pool_get_array(block % allFields,'indexToEdgeID',mp15_ids)
            case(3)
               call mpas_pool_get_array(block % allFields,'indexToVertexID',mp15_ids)
            end select
            write(mp15_unit) size(mp15_ids),mp15_ids
         end do
         do mp15_i=1,8
            select case(mp15_i)
            case(1)
               call mpas_pool_get_array(block % allFields,'cellsOnCell',mp15_conn)
            case(2)
               call mpas_pool_get_array(block % allFields,'edgesOnCell',mp15_conn)
            case(3)
               call mpas_pool_get_array(block % allFields,'verticesOnCell',mp15_conn)
            case(4)
               call mpas_pool_get_array(block % allFields,'cellsOnEdge',mp15_conn)
            case(5)
               call mpas_pool_get_array(block % allFields,'verticesOnEdge',mp15_conn)
            case(6)
               call mpas_pool_get_array(block % allFields,'edgesOnEdge',mp15_conn)
            case(7)
               call mpas_pool_get_array(block % allFields,'cellsOnVertex',mp15_conn)
            case(8)
               call mpas_pool_get_array(block % allFields,'edgesOnVertex',mp15_conn)
            end select
            write(mp15_unit) shape(mp15_conn),mp15_conn
         end do
         block => block % next
      end do
      close(mp15_unit)
      call get_environment_variable('MP15_INIT_ONLY',mp15_mode)
      if(trim(mp15_mode)=='1') then
         iErr=0
         return
      end if
"""
    t=once(t,marker,snap+marker);q.write_text(t)
p.write_text(instrument(original))
for variant,code in (("baseline",original_sort),("candidate",candidate_sort)):
    sortp.write_text(code)
    cmd(["make","-j4","gfortran","CORE="+core,"OPENMP=false" if core=="test" else "OPENMP=true","PRECISION="+precision],env=env,log=res/(variant+"-build.log"))
    shutil.copy2(src/(core+"_model"),res/(variant+"-model"))
    if variant=="baseline":
        for f in (src/"default_inputs").iterdir():
            if f.is_file():shutil.copy2(f,data/f.name)
cases=[("x1.40962",2,2,False),("x1.40962",4,4,False),("x4.163842",2,2,False),("x4.163842",4,4,False),("x1.40962",2,2,True),("x1.40962",2,4,False)] if core=="test" else [("x1.40962",2,2,True),("x1.40962",4,4,True)] + ([("x4.163842",2,2,True),("x4.163842",4,4,True)] if precision=="double" else [])
def set_nml(s,name,value):
    pat=r"(?im)^(\s*"+name+r"\s*=\s*).*$"
    assert re.search(pat,s),name
    return re.sub(pat,lambda m:m.group(1)+str(value),s)
def run(mesh,ranks,blocks,full,variant,trial,threads=1):
    folder=res/f"{mesh}-{ranks}r-{blocks}b-{threads}t-{int(full)}full-{variant}-{trial}";folder.mkdir()
    (folder/"grid.nc").symlink_to(data/(mesh+"-input.nc"))
    (folder/("graph.info.part."+str(blocks))).symlink_to(data/(mesh+".part."+str(blocks)))
    nml=(data/("namelist."+core)).read_text()
    nml=set_nml(nml,"config_number_of_blocks",0 if ranks==blocks else blocks)
    if core=="sw":
        for name,val in (("config_dt","60.0"),("config_run_duration","'00_00:10:00'"),("config_stats_interval","1")):nml=set_nml(nml,name,val)
    (folder/("namelist."+core)).write_text(nml)
    for f in data.glob("stream*"+core+"*"):
        s=f.read_text()
        if core=="sw":s=s.replace('output_interval="6:00:00"','output_interval="00:10:00"')
        (folder/f.name).write_text(s)
    e=env.copy();e["OMP_NUM_THREADS"]=str(threads);e["MP15_INIT_ONLY"]="0" if full else "1"
    start=time.perf_counter()
    try:
        cmd(["/usr/bin/time","-v","-o","resource.txt","mpirun","--oversubscribe","-np",str(ranks),"bash","-c",'exec /usr/bin/time -v -o "rank.${OMPI_COMM_WORLD_RANK}.resource" "$1"',"mp15",str(res/(variant+"-model"))],cwd=folder,env=e,log=folder/"stdout.log")
    except S.CalledProcessError as error:
        return folder,{"exit_code":error.returncode,"wall_s":time.perf_counter()-start}
    elapsed=time.perf_counter()-start
    stdout=(folder/"stdout.log").read_text()
    times=[float(x) for x in re.findall(r"MP15_DECOMP\s+\d+\s+([0-9.Ee+-]+)",stdout)]
    assert len(times)==ranks,(folder,times)
    rng=sorted(re.findall(r"MP15_RNG\s+([^\n]+)",stdout))
    rss=int(re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)",(folder/"resource.txt").read_text()).group(1))
    rank_metrics=[]
    for f in sorted(folder.glob("rank.*.resource")):
        txt=f.read_text()
        rank_metrics.append({"user_s":float(re.search(r"User time \(seconds\):\s*([0-9.]+)",txt).group(1)),"system_s":float(re.search(r"System time \(seconds\):\s*([0-9.]+)",txt).group(1)),"rss_kib":int(re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)",txt).group(1))})
    assert len(rank_metrics)==ranks
    suite=[]
    if core=="test" and full:
        for log in sorted(folder.glob("log.*")):
            for line in log.read_text(errors="replace").splitlines():
                if re.search(r"SUCCESS|FAILURE|tests PASSED|tests FAILED",line,re.I):suite.append(line.strip())
    return folder,{"exit_code":0,"wall_s":elapsed,"decomp_max_rank_s":max(times),"rss_kib_launcher":rss,"rng":rng,"suite":suite,"rank_metrics":rank_metrics,"cpu_total_s":sum(x["user_s"]+x["system_s"] for x in rank_metrics),"rank_max_rss_kib":max(x["rss_kib"] for x in rank_metrics),"rank_sum_peak_rss_kib":sum(x["rss_kib"] for x in rank_metrics)}
summary={"core":core,"precision":precision,"source_sha":sha,"baseline_sha":base,"cases":[]}
for mesh,ranks,blocks,full in cases:
    runs={v:[] for v in ("baseline","candidate")}
    for trial,variant in enumerate(("baseline","candidate","candidate","baseline")):
        folder,metrics=run(mesh,ranks,blocks,full,variant,trial)
        runs[variant].append((folder,metrics))
    statuses={v:[m["exit_code"] for f,m in runs[v]] for v in runs}
    if any(code!=0 for values in statuses.values() for code in values):
        row={"mesh":mesh,"ranks":ranks,"blocks":blocks,"full_simulation":full,"status":"RUN_FAILED","exit_codes":statuses}
        print(json.dumps(row),flush=True);summary["cases"].append(row)
        (res/"summary.json").write_text(json.dumps(summary,indent=2))
        continue
    a,b=runs["baseline"][0][0],runs["candidate"][0][0]
    if core=="test":
        files=sorted(f.name for f in a.glob("topology.*.bin"));assert len(files)==ranks
        equality=all((a/f).read_bytes()==(b/f).read_bytes() for f in files)
        assert equality,("topology mismatch",mesh,ranks,blocks)
        checks={"topology_bitwise_equal":equality}
    else:
        assert (a/"output.nc").exists() and (b/"output.nc").exists()
        with nc.Dataset(a/"output.nc") as x,nc.Dataset(b/"output.nc") as y:
            checks={}
            assert len(x.dimensions["Time"])>=2,"missing final output record"
            for name in ("u","h","tracers","divergence","vorticity","indexToCellID","cellsOnCell"):
                xx=np.asarray(x[name][:]);yy=np.asarray(y[name][:])
                assert np.all(np.isfinite(xx)) and np.all(np.isfinite(yy)),name
                checks[name]={"bitwise_equal":xx.tobytes()==yy.tobytes(),"max_abs_error":float(np.max(np.abs(xx-yy)))}
            assert all(v["bitwise_equal"] for v in checks.values()),checks
    metrics={v:[m for f,m in runs[v]] for v in runs}
    assert metrics["baseline"][0]["rng"]==metrics["candidate"][0]["rng"], "RNG state changed"
    if core=="test" and full:
        assert metrics["baseline"][0]["suite"], "official suite status not found"
        print("OFFICIAL_SUITE",json.dumps({v:metrics[v][0]["suite"] for v in metrics}),flush=True)
        assert metrics["baseline"][0]["suite"]==metrics["candidate"][0]["suite"], "official suite status changed"
        assert any("Sorting tests: SUCCESS" in line for line in metrics["candidate"][0]["suite"]), "sorting regression did not report success"
        assert not any(re.search(r"FAILURE|tests FAILED",line,re.I) for line in metrics["candidate"][0]["suite"]), "suite failure"
    med={v:{k:float(np.median([m[k] for m in metrics[v]])) for k in ("wall_s","decomp_max_rank_s","rss_kib_launcher","cpu_total_s","rank_max_rss_kib","rank_sum_peak_rss_kib")} for v in metrics}
    row={"mesh":mesh,"ranks":ranks,"blocks":blocks,"full_simulation":full,"checks":checks,"median":med,"decomp_speedup":med["baseline"]["decomp_max_rank_s"]/med["candidate"]["decomp_max_rank_s"],"wall_speedup":med["baseline"]["wall_s"]/med["candidate"]["wall_s"],"rng_equal_after_decomp":metrics["baseline"][0]["rng"]==metrics["candidate"][0]["rng"],"raw":metrics}
    print(json.dumps(row),flush=True);summary["cases"].append(row)
    (res/"summary.json").write_text(json.dumps(summary,indent=2))
# Restore exact tracked Staging files before an uninstrumented native build and suite.
p.write_text(original)
sortp.write_text(candidate_sort)
if core=="test":
    q.write_text(original_test_core)
assert not S.check_output(["git","-C",str(src),"diff","--name-only"],text=True).strip()
cmd(["make","-j4","gfortran","CORE="+core,"OPENMP=false" if core=="test" else "OPENMP=true","PRECISION="+precision],env=env,log=res/"exact-head-build.log")
folder=res/"exact-head";folder.mkdir()
sample=res/"x1.40962-2r-2b-1t-1full-candidate-1"
assert sample.exists()
for f in sample.iterdir():
    if f.name=="grid.nc" or f.name.startswith(("graph.info.part.","namelist.","streams.","stream_list.")):
        if f.is_symlink(): (folder/f.name).symlink_to(f.resolve())
        elif f.is_file(): shutil.copy2(f,folder/f.name)
cmd(["mpirun","--oversubscribe","-np","2",str(src/(core+"_model"))],cwd=folder,env=env,log=folder/"stdout.log")
if core=="test":
    logs="\n".join(f.read_text(errors="replace") for f in folder.glob("log.*"))
    assert "Sorting tests: SUCCESS" in logs
    assert not re.search(r"FAILURE|tests FAILED",logs,re.I), "exact-head suite failure"
else:
    with nc.Dataset(folder/"output.nc") as x:
        assert len(x.dimensions["Time"])>=2
        for name in ("u","h","tracers","divergence","vorticity"):
            assert np.all(np.isfinite(np.asarray(x[name][:])))
summary["exact_head_uninstrumented"]="PASS"
(res/"summary.json").write_text(json.dumps(summary,indent=2))
print("EXACT_HEAD_UNINSTRUMENTED PASS",sha,core,precision,flush=True)
print(json.dumps(summary,indent=2))
failures=[row for row in summary["cases"] if row.get("status")=="RUN_FAILED"]
assert all(core=="test" and row["ranks"]==2 and row["blocks"]==4 and row["exit_codes"]=={"baseline":[134,134],"candidate":[134,134]} for row in failures), "unexpected failure; inspect per-case evidence"
if failures:
    print("KNOWN_MULTIBLOCK_BLOCKER: baseline and candidate exit 134; not a pass",flush=True)

