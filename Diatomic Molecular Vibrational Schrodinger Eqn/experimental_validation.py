"""Experimental validation of the existing Fortran vibrational solver.

Place beside main.py, parameters.py and solver_scripts/. Run:
    python experimental_validation.py

All energies in output tables are in cm^-1 unless explicitly indicated.
No experimental transitions are fitted by this script. The harmonic constant
and measured D0 calibrate the potential; omega_e is itself spectroscopically
fitted, so this is not a wholly independent or ab initio prediction.
Requires NumPy, Matplotlib and gfortran; no network access at runtime.
"""
import argparse
import math
import subprocess
from datetime import datetime
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
# A narrower dimensionless box is sufficient for the six low-lying states.
RMIN, RMAX = -1.5, 3.0
GRID_SIZES = (1600, 3200)
NUM_STATES = 6
BIS_TOL, INVITER_TOL = 1e-13, 1e-11
H_PLANCK = 6.62607015e-34  # J s (exact)
C_LIGHT = 299792458.0     # m/s (exact)
HBAR = H_PLANCK / (2 * math.pi)
U_KG = 1.66053906892e-27 # kg, atomic mass constant (CODATA 2022)
J_PER_CM = 100 * H_PLANCK * C_LIGHT

# Source links are also copied into each run's report for reproducibility.
SOURCES = {
    'masses': 'NIST isotopic masses: https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl',
    'HCl_constants': 'NIST Huber-Herzberg compilation, H(35Cl) X ground state: https://webbook.nist.gov/cgi/cbook.cgi?ID=C7647010&Mask=1000',
    'HCl_D0': 'Martin and Hepburn, J. Chem. Phys. 109, 8139 (1998), D0=35748.2 +/- 0.8 cm^-1: https://pubs.aip.org/aip/jcp/article-abstract/109/19/8139/475863/Determination-of-bond-dissociation-energies-by',
    'HCl_bands': 'Rank, Eastman, Rao and Wiggins, JOSA 52, 1-7 (1962), Table II, observed v0: https://doi.org/10.1364/JOSA.52.000001',
    'CO_constants': 'NIST Huber-Herzberg compilation, 12C16O X ground state: https://webbook.nist.gov/cgi/cbook.cgi?ID=C630080&Mask=1000',
    'CO_D0': 'Phys. Rev. A 108, 042802 (2023), D0=89602.80 +/- 0.10 cm^-1: https://doi.org/10.1103/PhysRevA.108.042802',
    'CO_terms': 'Long et al., MethodsX 7, 101127 (2020), Table 2 experimental column, citing Coxon and Hajigeorgiou, Can. J. Phys. 70, 40-54 (1992): https://doi.org/10.1016/j.mex.2020.101127',
}
MOLECULES = {
    'HCl': dict(label='HCl (1H-35Cl)', masses_u=(1.00782503223, 34.968852682),
                omega_e=2990.9463, D0=35748.2, D0_unc=0.8, re_A=1.274552,
                experimental=np.array([0., 2885.9775, 5667.9841, 8346.782, 10922.81, 13396.19]),
                reference_note='Observed band origins, Rank et al., Table II; relative to v=0.'),
    'CO': dict(label='CO (12C-16O)', masses_u=(12., 15.99491461957),
               omega_e=2169.81358, D0=89602.80, D0_unc=0.10, re_A=1.128323,
               experimental=np.array([1081.701, 3225.042, 5341.833, 7432.210, 9496.241, 11533.994]),
               reference_note='Experimental term values, Long et al., Table 2 (ref. 16); ground term subtracted for comparison.'),
}


def molecular_parameters(m):
    """Use D0 and omega_e, without fitting the comparison band origins.

    D0 = De - ZPE_M, ZPE_M = omega_e/2 - omega_e**2/(16*De).
    Solve the quadratic for De (large positive root), all in cm^-1.
    The Morse and harmonic potentials share the same curvature at equilibrium.
    """
    w, d0 = m['omega_e'], m['D0']
    b = d0 + w/2
    de = (b + math.sqrt(b*b - w*w/4))/2
    m1, m2 = m['masses_u']
    mu_u = m1*m2/(m1+m2)
    mu = mu_u * U_KG
    de_j = de * J_PER_CM
    omega = 2 * math.pi * C_LIGHT * 100 * w
    k = mu * omega**2
    a = math.sqrt(k/(2*de_j))
    lam = math.sqrt(2*mu*de_j)/(a*HBAR)
    assert math.isclose(lam, 2*de/w, rel_tol=1e-12)
    if NUM_STATES - 0.5 >= lam:
        raise ValueError('Requested Morse states are not all bound.')
    # For this box, the physical separation is positive throughout.
    if m['re_A'] + RMIN/(a*1e-10) <= 0:
        raise ValueError('Left box boundary would imply negative bond length.')
    return dict(mu_u=mu_u, mu_kg=mu, De_cm=de, De_J=de_j,
                force_constant_N_m=k, a_inv_A=a*1e-10, lam=lam,
                morse_omega_exe_cm=w*w/(4*de),
                morse_ZPE_cm=w/2-w*w/(16*de))


def exact_energies(name, lam):
    n = np.arange(NUM_STATES, dtype=float)
    if name == 'harmonic':
        return (2*n+1)/lam
    return 2*(n+0.5)/lam - ((n+0.5)/lam)**2


def compile_solver(run):
    sources = sorted((ROOT/'solver_scripts').glob('*.f'))
    if not sources:
        raise FileNotFoundError('No .f files in solver_scripts/.')
    executable = run/'solver'
    cmd = ['gfortran', '-g', '-Wall', '-fcheck=all',
           *map(str, sources), '-o', str(executable)]
    with (run/'compilation.log').open('w') as log:
        subprocess.run(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
    return executable


def run_solver(executable, work, N, lam):
    (work/'results').mkdir(parents=True)
    params = f'{N}\n{RMIN:.17g}\n{RMAX:.17g}\n{lam:.17g}\n{NUM_STATES}\n{BIS_TOL:.17g}\n{INVITER_TOL:.17g}\n'
    (work/'solver_input.dat').write_text(params)
    with (work/'solver.log').open('w') as log:
        subprocess.run([str(executable)], cwd=work, input=params, text=True,
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    return work/'results'


def read_results(results, name, N):
    ev = np.loadtxt(results/f'eigenvalues_{name}.dat', ndmin=2)
    hist = np.loadtxt(results/f'r_history_{name}.dat', ndmin=2)
    grid = np.loadtxt(results/'1d_grid.dat', ndmin=1)
    if (ev.shape != (NUM_STATES, 2) or not np.array_equal(ev[:,0], np.arange(1, NUM_STATES+1))
            or not np.all(np.isfinite(ev)) or not np.all(np.diff(ev[:,1]) > 0)):
        raise ValueError(f'Invalid eigenvalues in {results}: {name}')
    if (grid.shape != (N+2,) or not np.allclose(grid, np.linspace(RMIN, RMAX, N+2), atol=1e-10, rtol=0)):
        raise ValueError(f'Unexpected grid in {results}')
    if hist.shape[1] != 3 or not np.all(np.isfinite(hist)) or np.any(hist[:,2] < 0):
        raise ValueError(f'Invalid residual history in {results}: {name}')
    residuals, iterations = [], []
    for state in range(1, NUM_STATES+1):
        block = hist[hist[:,0] == state]
        block = block[np.argsort(block[:,1])]
        if not len(block) or not np.array_equal(block[:,1], np.arange(1,len(block)+1)):
            raise ValueError(f'Missing/invalid residuals: {name}, state {state}')
        residuals.append(block[-1,2])
        iterations.append(len(block))
    if max(residuals) > INVITER_TOL:
        raise ValueError(f'Unconverged residual in {results}: {name}')
    return ev[:,1], np.array(residuals), np.array(iterations)


def comparison(exp_terms, harmonic, morse, h_exact, m_exact, coarse_h, coarse_m, adjacent=False):
    """Return transition comparisons. Adjacent spacings derived from same terms."""
    def transitions(x):
        return np.diff(x) if adjacent else x[1:]-x[0]
    obs = transitions(exp_terms)
    h, m = transitions(harmonic), transitions(morse)
    he, me = transitions(h_exact), transitions(m_exact)
    hc, mc = transitions(coarse_h), transitions(coarse_m)
    lower = np.arange(NUM_STATES-1) if adjacent else np.zeros(NUM_STATES-1)
    upper = np.arange(1, NUM_STATES)
    return np.column_stack((lower, upper, obs, h, m, h-obs, m-obs,
                            100*abs(h-obs)/obs, 100*abs(m-obs)/obs,
                            he, me, abs(h-he), abs(m-me), abs(h-hc), abs(m-mc)))


HEADER = ('v_lower v_upper experiment_cm-1 harmonic_cm-1 morse_cm-1 '
          'harmonic_signed_error_cm-1 morse_signed_error_cm-1 '
          'harmonic_abs_percent_error morse_abs_percent_error '
          'harmonic_exact_model_cm-1 morse_exact_model_cm-1 '
          'harmonic_discretization_error_cm-1 morse_discretization_error_cm-1 '
          'harmonic_grid_change_cm-1 morse_grid_change_cm-1')


def save_comparison(path, table):
    np.savetxt(path, table, header=HEADER, fmt=['%d','%d']+['%.10e']*13)


def print_table(report, label, table):
    report('\n'+label)
    report(f"{'Band':>9} {'Experiment':>14} {'Harmonic':>14} {'Morse':>14} {'H err %':>12} {'M err %':>12}")
    for row in table:
        report(f'{int(row[0])}->{int(row[1]):<5} {row[2]:14.4f} {row[3]:14.4f} {row[4]:14.4f} {row[7]:12.5f} {row[8]:12.5f}')
    for name, col in [('Harmonic',5),('Morse',6)]:
        err = table[:,col]
        report(f'{name} MAE: {np.mean(abs(err)):.6f} cm^-1; RMSE: {np.sqrt(np.mean(err**2)):.6f} cm^-1; max |error|: {max(abs(err)):.6f} cm^-1')
    report('Maximum absolute finite-difference transition error (H/M): '
           f'{max(table[:,11]):.6g} / {max(table[:,12]):.6g} cm^-1')
    report('Maximum coarse-to-fine transition change (H/M): '
           f'{max(table[:,13]):.6g} / {max(table[:,14]):.6g} cm^-1')


def plot_comparison(path, label, overtone, adjacent):
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    for row, table, title in [(0,overtone,'Transitions from v=0'), (1,adjacent,'Adjacent-level spacings')]:
        n = table[:,1].astype(int)
        ax = axes[row,0]
        ax.plot(n,table[:,2],'ko-',label='Experiment',zorder=3)
        ax.plot(n,table[:,3],'s--',color='tab:blue',label='Harmonic')
        ax.plot(n,table[:,4],'^--',color='tab:red',label='Morse')
        ax.set(title=title,xlabel='Upper vibrational quantum number',ylabel=r'Wavenumber (cm$^{-1}$)',xticks=n)
        ax.legend(); ax.grid(alpha=.25)
        ax = axes[row,1]
        ax.plot(n,table[:,5],'s-',color='tab:blue',label='Harmonic')
        ax.plot(n,table[:,6],'^-',color='tab:red',label='Morse')
        ax.axhline(0,color='black',linestyle=':',linewidth=1)
        ax.set(title=title+' — signed errors',xlabel='Upper vibrational quantum number',ylabel=r'Prediction − experiment (cm$^{-1}$)',xticks=n)
        ax.grid(alpha=.25); ax.legend()
    fig.suptitle(label+' — experimental vibrational validation',fontsize=15,fontweight='bold')
    fig.tight_layout(rect=[0,0,1,.96])
    fig.savefig(path/'experimental_comparison.png',dpi=350,bbox_inches='tight')
    return fig


def plot_levels(path, label, exp, h, m):
    fig, ax = plt.subplots(figsize=(7,7))
    for j, (vals,name,colour) in enumerate([(h-h[0],'Harmonic','tab:blue'),(exp-exp[0],'Experiment','black'),(m-m[0],'Morse','tab:red')]):
        for n,e in enumerate(vals):
            ax.hlines(e,j-.25,j+.25,color=colour,linewidth=2)
            ax.text(j+.28,e,f'{e:.1f}',fontsize=8,va='center',color=colour)
    ax.set(xlim=(-.45,2.75),xticks=[0,1,2],xticklabels=['Harmonic','Experiment','Morse'],ylabel=r'Energy relative to v=0 (cm$^{-1}$)',title=label+' — vibrational energy levels')
    ax.grid(axis='y',alpha=.2); fig.tight_layout()
    fig.savefig(path/'energy_levels.png',dpi=350,bbox_inches='tight')
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--no-show',action='store_true',help='Save figures without interactive windows.')
    args = parser.parse_args()
    run = ROOT/'error_analysis'/'experimental_validation'/datetime.now().strftime('run_%Y%m%d_%H%M%S_%f')
    run.mkdir(parents=True)
    print('Output directory:',run)
    with (run/'experimental_report.dat').open('w') as f:
        def report(*items):
            print(*items); print(*items,file=f,flush=True)
        report('Experimental validation: six J=0 vibrational states per molecule')
        report('Grid sizes:',GRID_SIZES,'dimensionless box:',(RMIN,RMAX))
        report('Bisection tolerance:',BIS_TOL,'Inverse iteration tolerance:',INVITER_TOL)
        report('Inputs: measured D0 and spectroscopic omega_e; De inferred from Morse ZPE.')
        report('Not a fully independent test: spectroscopic omega_e may incorporate some of the reference transitions.')
        report('Adjacent spacings are derived from the same reference terms, not additional independent measurements.')
        report('No rotational line positions, intensities or experimental wavefunctions are predicted or compared.')
        report('Reference term uncertainties not uniformly available; no statistical significance is claimed.')
        report('\nSources:')
        for source in SOURCES.values(): report(source)
        executable = compile_solver(run)
        for name,m in MOLECULES.items():
            path = run/name; path.mkdir()
            phys = molecular_parameters(m); de = phys['De_cm']; lam = phys['lam']
            report('\n'+'='*78); report(m['label']); report(m['reference_note'])
            metadata = {'omega_e_cm':m['omega_e'],'D0_cm':m['D0'],'D0_unc_cm':m['D0_unc'],'re_A':m['re_A'],**phys}
            with (path/'molecular_parameters.dat').open('w') as out:
                for k,v in metadata.items():
                    out.write(f'{k} {v:.15g}\n'); report(f'{k}: {v:.10g}')
            exp = m['experimental'] - m['experimental'][0]
            np.savetxt(path/'experimental_terms.dat',np.column_stack((np.arange(NUM_STATES),m['experimental'],exp)),fmt=['%d','%.10f','%.10f'],header=m['reference_note']+'\nv source_term_cm-1 relative_to_v0_cm-1')
            energies = {}
            for N in GRID_SIZES:
                report(f'Running N={N}, lambda={lam:.9g}')
                work = path/f'N_{N}'
                results = run_solver(executable,work,N,lam)
                energies[N] = {}
                for oscillator in ('harmonic','morse'):
                    ev,res,it = read_results(results,oscillator,N)
                    if oscillator == 'morse' and ev[-1] >= 1:
                        raise ValueError('Computed Morse state is not bound.')
                    energies[N][oscillator] = de*ev
                    exact = de*exact_energies(oscillator,lam)
                    report(f'{oscillator}: maximum residual={max(res):.4e}, maximum inverse iterations={max(it)}')
                    np.savetxt(work/f'{oscillator}_model_check.dat',np.column_stack((np.arange(NUM_STATES),ev,de*ev,exact,abs(de*ev-exact),res,it)),fmt=['%d']+['%.12e']*5+['%d'],header='v dimensionless_energy numerical_cm-1 exact_model_cm-1 abs_model_error_cm-1 final_residual iterations')
            coarse, fine = energies[GRID_SIZES[0]],energies[GRID_SIZES[-1]]
            h,morse = fine['harmonic'],fine['morse']
            he,me = de*exact_energies('harmonic',lam),de*exact_energies('morse',lam)
            # The zero point and D0 are calibration-related, not held-out tests.
            report(f'Numerical zero point (H/M) = {h[0]:.6f} / {morse[0]:.6f} cm^-1 (above potential minimum).')
            if name == 'CO': report(f'CO literature ground term = {m["experimental"][0]:.6f} cm^-1 (spectroscopically inferred; descriptive only).')
            report(f'Morse numerical D0 = {de-morse[0]:.6f} cm^-1 (calibration check, not independent validation).')
            overtone = comparison(exp,h,morse,he,me,coarse['harmonic'],coarse['morse'])
            adjacent = comparison(exp,h,morse,he,me,coarse['harmonic'],coarse['morse'],adjacent=True)
            save_comparison(path/'ground_state_transitions.dat',overtone)
            save_comparison(path/'adjacent_transitions.dat',adjacent)
            print_table(report,'Ground-state transitions (fundamental and overtones)',overtone)
            print_table(report,'Adjacent-level spacings (derived)',adjacent)
            plot_comparison(path,m['label'],overtone,adjacent)
            plot_levels(path,m['label'],exp,h,morse)
        report('\nCompleted. All raw solver files and comparison tables preserved in '+str(run))
    if not args.no_show: plt.show()
    else: plt.close('all')


if __name__ == '__main__':
    main()
