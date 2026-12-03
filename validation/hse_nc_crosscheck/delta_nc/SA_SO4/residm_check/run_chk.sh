set -u -o pipefail
cd /data/runs/stage2_nc/delta_nc/SA_SO4/residm_check
md5sum -c --quiet <(echo "$(md5sum < /data/runs/stage2_nc/delta_nc/SA_SO4/gamma_pbeo_WFK | cut -c1-32)  /data/runs/stage2_nc/delta_nc/SA_SO4/gamma_pbeo_WFK") || exit 81
${MPIRUN:?} abinit chk.abi > chk.log 2>&1 || exit $?
ncdump -p 9,17 -v reduced_coordinates_of_kpoints,eigenvalues chk_o_GSR.nc | sed -n "/^data:/,\$p" > chk_o_GSR_eigenvalues.txt
