#!/bin/bash
# usage: run_all.sh <cp2k.psmp> <version> <cases at the same time> [case ...]   (2 MPI ranks per case)
here=$(cd "$(dirname "$0")" && pwd)
export bin=$1 version=$2 here OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
n=$3; shift 3
cases=("$@"); [ ${#cases[@]} -eq 0 ] && cases=($(ls "$here/cases"))
one () {
  d=$here/runs/$version/$1; rm -rf "$d"; mkdir -p "$d"; cp "$here/cases/$1/run.inp" "$d/"; cd "$d" || exit
  nice -n 10 mpirun --bind-to none -n 2 "$bin" -i run.inp -o run.out > run.stdout 2>&1
  rm -f ./*.wfn*; echo "$version $1 done"
}
export -f one
printf '%s\n' "${cases[@]}" | xargs -P "$n" -I{} bash -c 'one {}'
echo ALL DONE
