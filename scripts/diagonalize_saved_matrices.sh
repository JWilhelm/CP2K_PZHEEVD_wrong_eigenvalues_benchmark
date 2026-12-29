# run_all.sh <build> <ranks>: the 24 Kr matrices (20 copies each) and the ReO3 matrix (20 copies)
W=/path; cd $W/0154_pzheevd_silent_failure/matrices; mkdir -p $1.$2
source /etc/profile >/dev/null 2>&1; module load chem CP2K/2026.2-foss-2025b-cpu >/dev/null 2>&1
export LD_LIBRARY_PATH=$W/0154_pzheevd_silent_failure/runtime_$1:/path:$LD_LIBRARY_PATH
export OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm
R="nice -n 10 mpirun --bind-to none -n $2"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
i=0; for f in $W/0138_dsyevd_failure/zheevd_Kr/*.bin; do i=$((i+1)); $R ./diagonalize_saved_matrices $f 20 $1.$2/kr$i.dat > $1.$2/kr$i.out 2>&1 < /dev/null; done &
OMP_NUM_THREADS=$((8/$2)) OPENBLAS_NUM_THREADS=$((8/$2)) $R ./diagonalize_saved_matrices $W/0134_all_electron_small_augmented_sets/x2c_abort_check/O3Re_save/failing_matrix.bin 20 $1.$2/reo3.dat > $1.$2/reo3.out 2>&1 < /dev/null; wait; echo ended > $1.$2/ended
