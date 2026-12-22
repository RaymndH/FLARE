#!/bin/bash
#SBATCH --partition=atar
#SBATCH --account=ebrahimian
#SBATCH --job-name=amrf_build
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --gres=gpu:rtx_pro_6000:1
#SBATCH --mem=64G
#SBATCH --time=00:45:00
#SBATCH --output=/scratch/raymond/flare_amr_follow/logs/build_gpu_sp_%j.out
# Copy of flare_dec15 (FLARE 7cab28cd5 + ERF 7ea754232 + local patches), branch fire-following-amr. GPU requested because the site hook asks for one on GPU code jobs.
set -eu
export TMPDIR=/scratch/raymond/tmp PATH=/scratch/raymond/cuda-12.8/bin:/usr/lib64/openmpi/bin:$PATH
export LD_LIBRARY_PATH=/scratch/raymond/flare_current/libs_par/lib:/scratch/raymond/cuda-12.8/lib64:/usr/lib64/openmpi/lib:${LD_LIBRARY_PATH:-}
export PKG_CONFIG_PATH=/scratch/raymond/flare_current/libs_par/lib/pkgconfig
cd /scratch/raymond/flare_amr_follow
cmake -S . -B build_gpu_sp -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CUDA_COMPILER=/scratch/raymond/cuda-12.8/bin/nvcc -DCMAKE_CUDA_ARCHITECTURES=120 -DCUDAToolkit_ROOT=/scratch/raymond/cuda-12.8 \
  -DMPI_CXX_COMPILER=/usr/lib64/openmpi/bin/mpicxx -DMPI_C_COMPILER=/usr/lib64/openmpi/bin/mpicc -DMPI_Fortran_COMPILER=/usr/lib64/openmpi/bin/mpif90 \
  -DCMAKE_Fortran_COMPILER=/usr/bin/gfortran \
  -DERF_ENABLE_MPI=ON -DERF_ENABLE_CUDA=ON -DERF_ENABLE_FIRE=ON -DERF_ENABLE_NETCDF=ON -DNETCDF_DIR=/scratch/raymond/flare_current/libs_par \
  -DHDF5_ROOT=/scratch/raymond/flare_current/libs_par -DHDF5_PREFER_PARALLEL=ON -DHDF5_C_COMPILER_EXECUTABLE=/scratch/raymond/flare_current/libs_par/bin/h5pcc -DHDF5_C_LIBRARY_hdf5=/scratch/raymond/flare_current/libs_par/lib/libhdf5.so -DHDF5_C_LIBRARY_hdf5_hl=/scratch/raymond/flare_current/libs_par/lib/libhdf5_hl.so "-DCMAKE_CXX_STANDARD_LIBRARIES=-lgfortran" -DERF_PRECISION=SINGLE -DERF_ENABLE_RRTMGP=ON -DERF_ENABLE_NOAHMP=ON -DKokkos_ARCH_BLACKWELL120=ON -DFLARE_ENABLE_UNIT_TESTS=OFF > logs/configure_gpu_sp.log 2>&1
echo "configure done $(date +%T)"
cmake --build build_gpu_sp -j 32 --target flare > logs/build_gpu_sp.log 2>&1 || { tail -40 logs/build_gpu_sp.log; exit 1; }
ls -la build_gpu_sp/flare && echo BUILD_DONE $(date)
