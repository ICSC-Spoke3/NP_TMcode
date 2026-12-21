#!/bin/bash

# Script settings
l_start=2 # first order to test
l_end=20 # last order to test
wavelength="1.000E-06" # wavelength to test (use your shortest one)
dielec_real="2.6015926E+00" # real part of dielectric function
dielec_imag="3.8710688E-04" # imaginary part of dielectric function
radius=$1 # radius is read from command line
ompthreads="" # OMP threads to use (default is "1,NPROC")
outputfile="convergence.csv"

# Script execution starts here.
# The script stops at the first problem, with a non-zero exit status, and
# keeps the folder of the failed order for inspection.
if [ "x${radius}" = "x" ]; then
    echo "ERROR: missing radius."
    echo "       Usage: convergence.sh RADIUS (in meters, for instance 1.26e-6)."
    exit 2
fi
if [ "x${ompthreads}" = "x" ]; then
    NPROC=$(nproc)
    ompthreads="1,${NPROC}" # OMP threads settings
fi
if [ "x${NPTMDIR}" = "x" ]; then
    echo "ERROR: environment variable NPTMDIR is not defined."
    echo "       Use \"export NPTMDIR=PATH_TO_NPTMCODE_INSTALL_DIR\","
    echo "       where the installation directory is the one containing"
    echo "       the COPYING license file."
    exit 1
fi
np_sphere="${NPTMDIR}/build/sphere/np_sphere"
parse_output="${NPTMDIR}/src/scripts/parse_output.py"
if [ ! -x "${np_sphere}" ]; then
    echo "ERROR: ${np_sphere} not found: build NP_TMcode first."
    exit 1
fi
# An np_sphere built with MPI is started with the MPI launcher, one process:
# without it, an MPI program may hang (Open MPI 5, for instance). The build
# is MPI if build/Makefile.in has -DUSE_MPI, or if np_sphere links an MPI
# library. MPIRUN in the environment replaces the default launcher.
launcher=""
mpi_build="no"
if grep -q -- "-DUSE_MPI" "${NPTMDIR}/build/Makefile.in" 2>/dev/null; then
    mpi_build="yes"
elif ldd "${np_sphere}" 2>/dev/null | grep -q "libmpi"; then
    mpi_build="yes"
fi
if [ "x${mpi_build}" = "xyes" ]; then
    if [ "x${MPIRUN}" != "x" ]; then
	launcher="${MPIRUN}"
    elif command -v mpirun > /dev/null 2>&1; then
	launcher="mpirun -n 1"
	# Open MPI binds a single process to one core: let the OpenMP threads
	# use the others.
	if mpirun --version 2>&1 | grep -q "Open MPI"; then
	    launcher="mpirun -n 1 --bind-to none"
	fi
    else
	echo "ERROR: np_sphere was built with MPI, but mpirun was not found: set MPIRUN"
	echo "       to the MPI launcher of one process (for instance \"srun -n 1\")."
	exit 1
    fi
    echo "np_sphere was built with MPI: it is started with \"${launcher}\"."
fi
# parse_output.py runs with python3 (no "python" command is needed).
if ! command -v python3 > /dev/null 2>&1; then
    echo "ERROR: python3 not found: it is needed to run parse_output.py."
    exit 1
fi
li=${l_start}
echo "#Wavelength,ScaSec,AbsSec,ExtSec,LM" > ${outputfile}
while [ $((li)) -le ${l_end} ]
do
    fold_index=$(printf "%02d" ${li})
    str_index=$(printf "%2d" ${li})
    folder="li_${fold_index}"
    echo $li
    mkdir -p $folder
    cd $folder
    cat > DEDFB <<EOF
   1  0
 1.0000000E+00 3.0000000E+15 1.0000000E+00  0    1    0   3
${wavelength}
    1
  1     ${radius}
 1.00000E+00
(${dielec_real},${dielec_imag})
0
EOF
    cat > DSPH <<EOF
    1   ${str_index}    0  149  300    0
 0.00E+00  0.00E+00  0.00E+00  0.00E+00  0.00E+00  0.00E+00
 0.00E+00  0.00E+00  0.00E+00  0.00E+00  0.00E+00  0.00E+00
 1
0
USE_DYN_ORDERS=0
EOF
    OMP_NUM_THREADS=${ompthreads} ${launcher} "${np_sphere}" DEDFB DSPH .
    status=$?
    if [ "x${status}" != "x0" ]; then
	echo "ERROR: np_sphere stopped with exit status ${status} at LM = ${li} (see ${folder})."
	exit ${status}
    fi
    python3 "${parse_output}" --app=SPH --in c_OSPH --out convergence
    status=$?
    if [ "x${status}" != "x0" -o ! -s convergence_ics.csv ]; then
	echo "ERROR: parse_output.py failed at LM = ${li} (see ${folder})."
	exit 1
    fi
    cd ..
    str_line=$(tail -1 ${folder}/convergence_ics.csv)
    echo "${str_line},${fold_index}" >> ${outputfile}
    rm -rf ${folder}
    li=$((li+1))
done
