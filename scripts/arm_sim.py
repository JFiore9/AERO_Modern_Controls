"""Python port of the AERO_Modern_Controls joint-space controllers.
Mirrors c2d (ZOH), lqrdjv, qpmcalc and each run* function line for line.
Weights, commands, times and models are parsed from the .m files."""
import re, numpy as np
from scipy.linalg import expm, solve_discrete_are

import os
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # scripts/ -> repo
CTRL = os.path.join(REPO, 'Joint Space Controllers') + os.sep

def c2d(A, B, T):
    n, m = A.shape[0], B.shape[1]
    Z = np.zeros((n + m, n + m)); Z[:n, :n] = A; Z[:n, n:] = B
    E = expm(Z * T)
    return E[:n, :n], E[:n, n:]

def lqrdjv(a, b, q, r, Ts):
    nx, nu = a.shape[0], b.shape[1]
    nn = np.zeros((nx, nu)); n = nx + nu
    M = np.block([[-a.T, np.zeros((nx, nu)), q, nn],
                  [-b.T, np.zeros((nu, nu)), nn.T, r],
                  [np.zeros((nx, nx)), np.zeros((nx, nu)), a, b],
                  [np.zeros((nu, nx)), np.zeros((nu, nu)), np.zeros((nu, nx)), np.zeros((nu, nu))]])
    phi = expm(M * Ts)
    QQ = phi[n:, n:].T @ phi[:n, n:]; QQ = (QQ + QQ.T) / 2
    Qd, Rd, Nd = QQ[:nx, :nx], QQ[nx:, nx:], QQ[:nx, nx:]
    ad, bd = c2d(a, b, Ts)
    P = solve_discrete_are(ad, bd, Qd, Rd, s=Nd)
    K = np.linalg.solve(Rd + bd.T @ P @ bd, bd.T @ P @ ad + Nd.T)
    return K, np.linalg.eigvals(ad - bd @ K)

def qpmcalc(A, B, C, D):
    n, m = A.shape[1], B.shape[1]
    qi = np.linalg.inv(np.block([[A, B], [C, D]]))
    return qi[:A.shape[0], n:n + m], qi[A.shape[0]:A.shape[0] + C.shape[0], n:n + m]

# ---------------- parse a controller file ----------------
def mat(src, name):
    mm = re.search(r'(?m)^\s*' + re.escape(name) + r'\s*=\s*\[(.*?)\];', src, re.S)
    rows = [r for r in re.split(r';', mm.group(1)) if r.strip()]
    return np.array([[float(v) for v in re.split(r'[,\s]+', r.replace('...', ' ').strip()) if v] for r in rows])

def diagw(src, name, n):
    W = np.eye(n)
    for i, v in re.findall(r'(?m)^\s*' + name + r'\((\d),\d\)\s*=\s*([-\d.eE]+);', src):
        W[int(i) - 1, int(i) - 1] = float(v)
    return W

def scal(src, name):
    return float(re.search(r'(?m)^\s*' + re.escape(name) + r'\s*=\s*([-\d.eE]+)', src).group(1))

def load(fname):
    s = open(CTRL + fname).read()
    d = dict(src=s, A=mat(s, 'A'), B=mat(s, 'B'))
    tau = scal(s, 'tau_s') if re.search(r'(?m)^tau_s', s) else scal(s, 'act.tau')
    d['tau'] = tau
    d['ue'] = mat(s, 'ue').ravel() if re.search(r'(?m)^\s*ue\s*=\s*\[', s) else None
    if re.search(r'(?m)^\s*ue_true', s):
        d['ue_true'] = mat(s, 'ue_true').ravel()
        d['A_true'], d['B_true'] = mat(s, 'A_true'), mat(s, 'B_true')
    d['T_s'], d['stepSize'], d['tf'] = scal(s, 'T_s'), scal(s, 'stepSize'), scal(s, 'tf_s')
    d['Q'], d['R'] = diagw(s, 'Q', 9), diagw(s, 'R', 3)
    d['Qi'], d['S'] = diagw(s, 'Qi', 3), diagw(s, 'S', 3)
    if re.search(r'(?m)^theta1Cmd_deg', s):
        d['ym_deg'] = np.array([scal(s, f'theta{j}Cmd_deg') for j in (1, 2, 3)])
        d['x0_deg'] = np.array([scal(s, f'theta{j}_deg') for j in (1, 2, 3)])
    else:
        d['ym_deg'] = np.zeros(3)
        d['x0_deg'] = np.array([scal(s, f'theta{j}Initial_deg') for j in (1, 2, 3)])
    return d

def aug(A, B, tau):
    Aa = np.block([[A, B], [np.zeros((3, 6)), -np.eye(3) / tau]])
    Ba = np.vstack([np.zeros((6, 3)), np.eye(3) / tau])
    return Aa, Ba

H = np.hstack([np.eye(3), np.zeros((3, 6))]); Dm = np.zeros((3, 3))

def setup(d, mis):
    Aa, Ba = aug(d['A'], d['B'], d['tau'])
    if mis:
        Ap, Bp = aug(d['A_true'], d['B_true'], d['tau'])
        _, GAMd = c2d(Ap, np.vstack([d['B_true'], np.zeros((3, 3))]), d['stepSize'])
        dist = GAMd @ (d['ue'] - d['ue_true'])
    else:
        Ap, Bp, dist = Aa, Ba, np.zeros(9)
    x0 = np.concatenate([np.deg2rad(d['x0_deg']), np.zeros(6)])
    return Aa, Ba, Ap, Bp, dist, x0

def frames(d):
    return int(round(d['tf'] / d['stepSize'])), int(round(d['T_s'] / d['stepSize']))

# ---------------- run functions ----------------
def runSDR(d, mis=False):
    Aa, Ba, Ap, Bp, dist, x = setup(d, mis)
    K, E = lqrdjv(Aa, Ba, d['Q'], d['R'], d['T_s'])
    PH, GA = c2d(Ap, Bp, d['stepSize']); N, cm = frames(d)
    u = -K @ x; X = [x]; hc = 0
    for i in range(N):
        if hc == cm: u = -K @ x; hc = 0
        x = PH @ x + GA @ u + dist; X.append(x); hc += 1
    return np.arange(N + 1) * d['stepSize'], np.rad2deg(np.array(X)[:, :3]), E

def runNZSP(d, mis=False):
    Aa, Ba, Ap, Bp, dist, x = setup(d, mis); ym = np.deg2rad(d['ym_deg'])
    PT, GT = c2d(Aa, Ba, d['T_s']); P12, P22 = qpmcalc(PT - np.eye(9), GT, H, Dm)
    K, E = lqrdjv(Aa, Ba, d['Q'], d['R'], d['T_s'])
    Nn = (P22 + K @ P12) @ ym; u = Nn - K @ x
    PH, GA = c2d(Ap, Bp, d['stepSize']); N, cm = frames(d); X = [x]; hc = 0
    for i in range(N):
        if hc == cm: u = Nn - K @ x; hc = 0
        x = PH @ x + GA @ u + dist; X.append(x); hc += 1
    return np.arange(N + 1) * d['stepSize'], np.rad2deg(np.array(X)[:, :3]), E

def runPI_NZSP(d, mis=False):
    Aa, Ba, Ap, Bp, dist, x = setup(d, mis); ym = np.deg2rad(d['ym_deg']); n, p, m = 9, 3, 3
    PT, GT = c2d(Aa, Ba, d['T_s']); P12, P22 = qpmcalc(PT - np.eye(n), GT, H, Dm)
    Ai = np.block([[Aa, np.zeros((n, p))], [H, np.zeros((p, p))]]); Bi = np.vstack([Ba, np.zeros((p, m))])
    K, E = lqrdjv(Ai, Bi, np.block([[d['Q'], np.zeros((n, p))], [np.zeros((p, n)), d['Qi']]]), d['R'], d['T_s'])
    K1, K2 = K[:, :n], K[:, n:]
    Nn = (P22 + K1 @ P12) @ ym; yI = np.zeros(p)
    u = Nn - K1 @ x - K2 @ yI; yI = yI + d['T_s'] * (H @ x + Dm @ u - ym)
    PH, GA = c2d(Ap, Bp, d['stepSize']); N, cm = frames(d); X = [x]; hc = 0
    for i in range(N):
        if hc == cm:
            u = Nn - K1 @ x - K2 @ yI; yI = yI + d['T_s'] * (H @ x + Dm @ u - ym); hc = 0
        x = PH @ x + GA @ u + dist; X.append(x); hc += 1
    return np.arange(N + 1) * d['stepSize'], np.rad2deg(np.array(X)[:, :3]), E

def runPI_SDR(d, mis=False):
    Aa, Ba, Ap, Bp, dist, x = setup(d, mis); n, p, m = 9, 3, 3
    Ai = np.block([[Aa, np.zeros((n, p))], [H, np.zeros((p, p))]]); Bi = np.vstack([Ba, np.zeros((p, m))])
    K, E = lqrdjv(Ai, Bi, np.block([[d['Q'], np.zeros((n, p))], [np.zeros((p, n)), d['Qi']]]), d['R'], d['T_s'])
    K1, K2 = K[:, :n], K[:, n:]; yI = np.zeros(p)
    u = -K1 @ x - K2 @ yI; yI = yI + d['T_s'] * H @ x
    PH, GA = c2d(Ap, Bp, d['stepSize']); N, cm = frames(d); X = [x]; U = [u]; hc = 0
    for i in range(N):
        if hc == cm: u = -K1 @ x - K2 @ yI; yI = yI + d['T_s'] * H @ x; hc = 0
        x = PH @ x + GA @ u + dist; X.append(x); U.append(u); hc += 1
    X = np.array(X); return np.arange(N + 1) * d['stepSize'], np.rad2deg(X[:, :3]), E, X, np.array(U)
