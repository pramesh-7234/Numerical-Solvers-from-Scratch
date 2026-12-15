import subprocess
import glob
import os
import parameters as p

os.makedirs("solver_scripts", exist_ok=True)
os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)

# ----------------------------------------------------------------
# Give a description of the program and the .f files here
# ----------------------------------------------------------------


# ----------------------------------------------------------------
# Compiling Fortran source files
# ----------------------------------------------------------------

subprocess.run(
    ["gfortran", "-g", "-Wall", "-fcheck=all",
     *glob.glob("solver_scripts/*.f"),
     "-o", "solver"],
    check=True
)

# ----------------------------------------------------------------
# Executing the solver
# ----------------------------------------------------------------

params = f"{p.N}\n{p.rmin}\n{p.rmax}\n{p.lam}\n" \
         f"{p.num_states}\n{p.bis_tol}\n{p.inviter_tol}"

result = subprocess.run(
    ["./solver"],
    input=params,
    text=True,
    capture_output=False,
    check=True
)
