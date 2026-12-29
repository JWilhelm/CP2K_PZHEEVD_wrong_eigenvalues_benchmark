T=/tmp/build$1; W=$PWD; U=$T/bin/cp_cfm_diag_unittest.psmp; source /etc/profile >/dev/null 2>&1; module load chem CP2K/2026.2-foss-2025b-cpu >/dev/null 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm LD_LIBRARY_PATH=$T/src:/path:$LD_LIBRARY_PATH
for n in 1 2 4 6; do for c in none 1 20 60; do P=""; [ $c = none ] || P="-x LD_PRELOAD=$W/unittest/libinject.so -x INJECT_CALL=$c"
 timeout 20 nice mpirun --bind-to none -n $n $P $U < /dev/null > unittest/v2.$n.$c 2>&1; echo "ranks $n injected $c exit $? repeated $(grep -c 'again with PZHEEV' unittest/v2.$n.$c) $(grep -m1 -i 'ERROR STOP' unittest/v2.$n.$c)"; done; done
