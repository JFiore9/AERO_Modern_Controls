import os, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from arm_sim import *   # also provides REPO

OUT = os.path.join(REPO, 'results', 'joint_space_comparisons'); os.makedirs(OUT, exist_ok=True)
C1, C2, CD = '#257de0', '#f47230', '#3a3a3a'
UE_TRUE_DERIVED = np.array([0, -4.5932, -8.8118])   # G_loaded(q_e) from the derivation

sdr, nz, nzm = load('joint_SDR_3DOF.m'), load('joint_NZSP_3DOF.m'), load('joint_NZSP_3DOF_misModeledMass.m')
pi, pim = load('joint_PI_NZSP_3DOF.m'), load('joint_PI_NZSP_3DOF_misModeledMass.m')
# No SDR_3DOF_misModeledMass.m exists: SDR gains/IC with the mismodeled plant and
# holding-torque disturbance used by every other *_misModeledMass file.
sdrm = dict(sdr); sdrm.update(A_true=nzm['A_true'], B_true=nzm['B_true'], ue_true=nzm['ue_true'])

def with_ue(d, ue_true):
    e = dict(d); e['ue_true'] = ue_true; return e

def fig(name, title, ra, rb, la, lb, cmd=None):
    ta, ya = ra[:2]; tb, yb = rb[:2]
    assert np.allclose(ta, tb); dlt = yb - ya
    f, ax = plt.subplots(3, 2, figsize=(11, 7.5), sharex=True)
    for j in range(3):
        a = ax[j, 0]; a.plot(ta, ya[:, j], color=C1, lw=2, label=la); a.plot(tb, yb[:, j], color=C2, lw=2, label=lb)
        if cmd is not None: a.axhline(cmd[j], color='0.55', ls='--', lw=1, label='command')
        a.set_ylabel(rf'$\theta_{j+1}$ [deg]')
        b = ax[j, 1]; b.plot(ta, dlt[:, j], color=CD, lw=2); b.axhline(0, color='0.75', lw=1)
        b.set_ylabel(rf'$\Delta\theta_{j+1}$ [deg]')
        b.text(0.98, 0.92, f'final {dlt[-1, j]:+.2f}°   max|Δ| {np.abs(dlt[:, j]).max():.2f}°',
               transform=b.transAxes, ha='right', va='top', fontsize=9, color='0.25')
        for x in (a, b): x.grid(color='0.9', lw=0.8); x.spines[['top', 'right']].set_visible(False)
    ax[0, 0].legend(frameon=False, fontsize=9, loc='best')
    ax[0, 0].set_title('Joint angle', fontsize=10, loc='left')
    ax[0, 1].set_title(f'Difference: {lb} − {la}', fontsize=10, loc='left')
    ax[2, 0].set_xlabel('Time [s]'); ax[2, 1].set_xlabel('Time [s]')
    f.suptitle(title, fontsize=12, x=0.01, ha='left'); f.tight_layout()
    f.savefig(f'{OUT}/{name}.png', dpi=150); plt.close(f)
    return dlt

res = {}
for tag, ue_t in [('', None), ('_ueTrueDerived', UE_TRUE_DERIVED)]:
    m = (lambda d: d) if ue_t is None else (lambda d: with_ue(d, ue_t))
    sub = '' if ue_t is None else '  [ue_true = G_loaded(q_e) = (0, −4.59, −8.81) N·m]'
    r_sdr, r_sdrm = runSDR(sdr), runSDR(m(sdrm), True)
    r_nz, r_nzm = runNZSP(nz), runNZSP(m(nzm), True)
    r_pi, r_pim = runPI_NZSP(pi), runPI_NZSP(m(pim), True)
    res['01_SDR_vs_SDRmis' + tag] = fig('01_SDR_vs_SDRmis' + tag, 'SDR: nominal vs mismodeled mass — SDR gains are UNSTABLE on the true plant (max|z| = 1.037)' + sub,
                                        r_sdr, r_sdrm, 'SDR', 'SDR mis.', np.zeros(3))
    res['02_NZSP_vs_NZSPmis' + tag] = fig('02_NZSP_vs_NZSPmis' + tag, 'NZSP: nominal vs mismodeled mass' + sub,
                                          r_nz, r_nzm, 'NZSP', 'NZSP mis.', nz['ym_deg'])
    if ue_t is None:
        res['03_NZSP_vs_PINZSP'] = fig('03_NZSP_vs_PINZSP', 'Nominal plant: NZSP vs PI-NZSP',
                                       r_nz, r_pi, 'NZSP', 'PI-NZSP', nz['ym_deg'])
    res['04_NZSPmis_vs_PINZSPmis' + tag] = fig('04_NZSPmis_vs_PINZSPmis' + tag,
                                               'Mismodeled mass: NZSP vs PI-NZSP' + sub,
                                               r_nzm, r_pim, 'NZSP mis.', 'PI-NZSP mis.', nz['ym_deg'])
    for nm, r in [('NZSPmis', r_nzm), ('PINZSPmis', r_pim), ('SDRmis', r_sdrm)]:
        print(tag or 'as-is', nm, 'final theta', np.round(r[1][-1], 2), 'max|z|', round(np.abs(r[2]).max(), 4))
for k, v in res.items():
    print(f'{k:36s} final Δ {np.round(v[-1], 2)}  max|Δ| {np.round(np.abs(v).max(0), 2)}')
