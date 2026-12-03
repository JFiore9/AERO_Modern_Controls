"""Discrete-time modal characteristics and unit-circle plot.
Python twin of functions/stateSpace/discreteCharacteristics.m."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def discrete_characteristics(PHI, T, state_names=None, tol=1e-9):
    """Eigenvalues of PHI mapped to s = ln(z)/T, with wn, zeta, tau and
    the dominant state of each eigenvector. Sorted slowest (largest |z|) first."""
    z, V = np.linalg.eig(PHI)
    idx = np.argsort(-np.abs(z)); z, V = z[idx], V[:, idx]
    s = np.log(z.astype(complex)) / T
    rows = []
    for k in range(len(z)):
        wn = abs(s[k])
        if wn < tol:
            zeta, tau = np.nan, np.inf
        else:
            zeta = -s[k].real / wn
            tau = -1 / s[k].real if abs(s[k].real) > tol else np.inf
        v = np.abs(V[:, k]); v = v / v.max()
        dom = [state_names[i] for i in np.argsort(-v)[:2] if v[i] > 0.1] if state_names else []
        mag = abs(z[k])
        stab = 'unstable' if mag > 1 + tol else ('marginal' if mag > 1 - tol else 'stable')
        rows.append(dict(z=z[k], mag=mag, s=s[k], wn=wn, zeta=zeta, tau=tau, dominant=dom, stability=stab))
    return rows, V

def plot_unit_circle(rows, T, title, outfile, zoom=(0.955, 1.02, 0.03)):
    col = {'stable': '#257de0', 'marginal': '#f2a600', 'unstable': '#f47230'}
    f, axs = plt.subplots(1, 2, figsize=(10, 4.6))
    th = np.linspace(0, 2 * np.pi, 600)
    for k, ax in enumerate(axs):
        ax.plot(np.cos(th), np.sin(th), color='0.35', lw=1.2)
        ax.axhline(0, color='0.85', lw=0.8); ax.axvline(0, color='0.85', lw=0.8)
        seen = set()
        for r in rows:
            lab = r['stability'] if r['stability'] not in seen else None; seen.add(r['stability'])
            ax.plot(r['z'].real, r['z'].imag, 'x', ms=10, mew=2.2, color=col[r['stability']], label=lab)
        ax.set_aspect('equal'); ax.grid(color='0.92', lw=0.8)
        ax.set_xlabel('Re($z$)'); ax.set_ylabel('Im($z$)')
        ax.spines[['top', 'right']].set_visible(False)
    axs[0].set_xlim(-1.15, 1.15); axs[0].set_ylim(-1.15, 1.15)
    axs[0].set_title('Unit circle', fontsize=10, loc='left')
    x0, x1, h = zoom
    axs[0].add_patch(plt.Rectangle((x0, -h), x1 - x0, 2 * h, fill=False, ls='--', color='0.4', lw=1))
    axs[1].set_xlim(x0, x1); axs[1].set_ylim(-h, h)
    axs[1].set_title('Zoom near $z = 1$', fontsize=10, loc='left')
    zr = sorted([r for r in rows if x0 < r['z'].real < x1 and abs(r['z'].imag) < h], key=lambda r: r['z'].real)
    for i, r in enumerate(zr):   # label the clustered poles, alternating above/below
        axs[1].annotate(f"{r['z'].real:.4f}", (r['z'].real, r['z'].imag), textcoords='offset points',
                        xytext=(0, 10 if i % 2 == 0 else -17), ha='center', fontsize=7.5, color='0.25')
    mult = sum(1 for r in rows if abs(r['z'] - rows[-1]['z']) < 1e-6)
    if mult > 1:
        axs[0].annotate(f'×{mult} (actuators)', (rows[-1]['z'].real, 0), textcoords='offset points',
                        xytext=(0, 12), ha='center', fontsize=8.5, color='0.25')
    axs[1].legend(*axs[0].get_legend_handles_labels(), frameon=False, fontsize=9, loc='upper left')
    f.suptitle(title, fontsize=11, x=0.01, ha='left'); f.tight_layout()
    f.savefig(outfile + '.pdf'); f.savefig(outfile + '.png', dpi=200); plt.close(f)
