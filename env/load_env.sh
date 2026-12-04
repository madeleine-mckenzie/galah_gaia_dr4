# Source this to get the project environment on Sherlock:  source env/load_env.sh
# Science stack from Sherlock modules (current PyPI NumPy wheels need glibc >= 2.28;
# Sherlock has 2.17), pure-Python extras (emcee, pyyaml) in a thin venv on top.
ml purge >/dev/null 2>&1
ml devel math viz python/3.12.1 py-numpy/1.26.3_py312 py-scipy/1.12.0_py312 \
   py-pandas/2.2.1_py312 py-pyarrow/18.1.0_py312 py-h5py/3.10.0_py312 py-matplotlib/3.8.3_py312 \
   py-jupyterlab/4.3.2_py312 >/dev/null 2>&1
source "$HOME/envs/galah_gaia_dr4/bin/activate"   # own venv (astropy etc.), --system-site-packages over the modules; pins in env/requirements-venv.txt
export PYTHONPATH="$HOME/projects/galah_gaia_dr4/src${PYTHONPATH:+:$PYTHONPATH}"
