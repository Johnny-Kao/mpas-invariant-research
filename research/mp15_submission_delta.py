"""Reconstruct MP-15's selected two-file delta from released source.

This is research handoff tooling, not part of the proposed upstream commits.
"""
from pathlib import Path
import sys, subprocess, difflib, hashlib

src=Path(sys.argv[1])
assert subprocess.check_output(["git","-C",str(src),"rev-parse","HEAD"],text=True).strip() == "f34984b2c89353cf31c235b08d3b4acd96b37bb3"

def once(s,a,b):
    assert s.count(a)==1,(a,s.count(a))
    return s.replace(a,b,1)

sort=src/"src/framework/mpas_sort.F"
old=sort.read_text()
start=old.index("   subroutine mpas_quicksort_2dint(")
end=old.index("   end subroutine mpas_quicksort_2dint",start)
body=old[start:end]
begin=body.index("         s = l\n")
finish=body.index("\n         temp(:) = array(:,s)",begin)
inner=body[begin:finish].rstrip("\n")
new=once(body,"      real :: rnd","      real :: rnd\n      logical :: all_equal")
new=once(new,"      if (nArray < 1) return","      if (nArray < 1) return\n\n      all_equal = all(array(1,:) == array(1,1))")
new=once(new,inner,"         ! Equal keys would advance s to r with only self-swaps.\n         if (all_equal) then\n            s = r\n         else\n"+"\n".join("   "+line for line in inner.splitlines())+"\n         end if")
fix=old[:start]+new+old[end:]
assert new.count("call random_number(rnd)")==1

test=src/"src/core_test/mpas_test_core_sorting.F"
original=test.read_text()
addition="""
   !***********************************************************************
   !
   !  routine test_core_test_sorting_2dint
   !
   !> \\brief   Tests equal-key integer sorting and preservation of associated values
   !
   !-----------------------------------------------------------------------
   subroutine test_core_test_sorting_2dint(err)

      use mpas_sort, only : mpas_quicksort

      implicit none

      integer, intent(out) :: err

      integer, parameter :: n = 8
      integer :: i, m, r, pivot, nseed
      integer, dimension(2,n) :: pairs, expected
      integer, dimension(2) :: temp
      integer, dimension(n) :: keys
      integer, allocatable, dimension(:) :: seed, expected_seed, actual_seed
      real :: rnd
      logical :: failed

      err = 0
      call random_seed(size=nseed)
      allocate(seed(nseed), expected_seed(nseed), actual_seed(nseed))
      call random_seed(get=seed)

      !
      ! For equal keys, only the pivot swaps affect the associated values.
      ! Check the permutation and random-number state, including empty and
      ! single-element arrays.
      !
      do m = 0, n
         pairs(1,:) = 42
         pairs(2,:) = [(i, i=1,n)]
         expected = pairs

         call random_seed(put=seed)
         if (m > 0) then
            do r = m, min(2,m), -1
               call random_number(rnd)
               pivot = 1 + int(rnd * real(r-1))
               temp(:) = expected(:,pivot)
               expected(:,pivot) = expected(:,r)
               expected(:,r) = temp(:)
            end do
         end if
         call random_seed(get=expected_seed)

         call random_seed(put=seed)
         call mpas_quicksort(m, pairs(:,1:m))
         call random_seed(get=actual_seed)

         if (any(pairs /= expected) .or. any(actual_seed /= expected_seed)) then
            err = err + 1
         end if
      end do
      if (err /= 0) call mpas_log_write('    integer pairs, equal keys: FAILURE')

      !
      ! Mixed keys must be sorted without losing or mismatching associated values.
      !
      keys = [3, 1, 3, 2, 1, 2, 3, 1]
      pairs(1,:) = keys
      pairs(2,:) = [(i, i=1,n)]
      call mpas_quicksort(n, pairs)

      failed = any(pairs(1,1:n-1) > pairs(1,2:n))
      do i = 1, n
         if (count(pairs(2,:) == i) /= 1) failed = .true.
      end do
      if (.not. failed) then
         failed = any(pairs(1,:) /= keys(pairs(2,:)))
      end if
      if (failed) then
         err = err + 1
         call mpas_log_write('    integer pairs, mixed keys: FAILURE')
      end if

      call random_seed(put=seed)
      deallocate(seed, expected_seed, actual_seed)

   end subroutine test_core_test_sorting_2dint

"""
updated=once(original,"      err = 0\n\n   end subroutine test_core_test_sorting","      call test_core_test_sorting_2dint(err)\n\n   end subroutine test_core_test_sorting")
updated=once(updated,"\nend module test_core_sorting","\n"+addition+"\nend module test_core_sorting")
for name,rel,a,b in [("fix","src/framework/mpas_sort.F",old,fix),("test","src/core_test/mpas_test_core_sorting.F",original,updated)]:
    patch="".join(difflib.unified_diff(a.splitlines(True),b.splitlines(True),fromfile="a/"+rel,tofile="b/"+rel))
    Path("mp15-"+name+".patch").write_text(patch)
    print(name,hashlib.sha256(patch.encode()).hexdigest(),flush=True)

# Compile the exact new test routine against the original and proposed sorter.
# Only the module's logging dependency is replaced in this isolated check.
# Full upstream Test Core validation belongs to Staging.
for name, code in [("baseline",body),("candidate",new)]:
    routine=code.replace("call mpas_log_write('Quicksort exhausted its stack.', MPAS_LOG_ERR)","error stop 'Quicksort stack'")
    wrapper="""module mpas_sort
implicit none
interface mpas_quicksort
module procedure mpas_quicksort_2dint
end interface
contains
"""+routine+"""
end subroutine mpas_quicksort_2dint
end module
module mpas_log
contains
subroutine mpas_log_write(s)
character(len=*), intent(in) :: s
write(*,'(a)') s
end subroutine
end module
module check
use mpas_log
contains
"""+addition+"""
end module
program run
use check
implicit none
integer :: err
call test_core_test_sorting_2dint(err)
if(err /= 0) stop 1
write(*,*) 'MP15 upstream-style tests: PASS'
end program
"""
    Path("mp15-check.f90").write_text(wrapper)
    for flags in ([],["-fdefault-real-8","-fdefault-double-8"]):
        subprocess.run(["gfortran","-O2","-fcheck=all","-ffree-line-length-none",*flags,"mp15-check.f90","-o","mp15-check"],check=True)
        subprocess.run(["./mp15-check"],check=True)
        print(name, "double" if flags else "single", "PASS",flush=True)
