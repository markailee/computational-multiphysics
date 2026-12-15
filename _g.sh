# usage: _g.sh NEW_EXE [compare_cases args]
export PATH=/home/lwa/program/mpich-5.0.2/bin:/usr/local/bin:/usr/bin:/bin
cd /mnt/d/LessonTeaching/计算多物理场/课件
NEW=$1; shift
python3 tests/regression/compare_cases.py --old /home/lwa/mp-ref/multiphysics_phase0 --new $NEW --timeout 40 --jobs 12 "$@"
