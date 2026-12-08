#!/usr/bin/env python3
"""
optional checks of shsyn and shana against an independent synthesis
based on the SHTOOLS Legendre functions

requires numpy, pyshtools, netCDF4, and the gmt executable (xyz2grd)

the vector output of shsyn is also compared with the gradient routine
of SHTOOLS (SHCoeffs.gradient), independent of the reference synthesis
below: for the gradient of a scalar field (shsyn out_mode 4), and for a
toroidal field, whose components are those of the gradient of the
toroidal scalar divided by sqrt(l(l+1)), rotated by 90 degrees

usage: check_independent.py [--bin bin/x86_64] [--lmax 40]

conventions (as in shansyn): real, fully normalized harmonics
including the Condon-Shortley phase, equal to SHTOOLS 'ortho'
normalization with csphase=-1; vector fields u = sum P B_lm + T C_lm
with u_theta = d_th Y_P + 1/sin d_ph Y_T, u_phi = 1/sin d_ph Y_P - d_th Y_T,
divided by sqrt(l(l+1))
"""
import argparse, os, subprocess, tempfile
import numpy as np
import pyshtools as pysh
import netCDF4

def rand_coeffs(lmax, seed, zero_l0=False):
    rng = np.random.default_rng(seed)
    c = rng.standard_normal((2, lmax+1, lmax+1))
    for l in range(lmax+1):
        c[:, l, l+1:] = 0.0
    c[1, :, 0] = 0.0
    if zero_l0:
        c[:, 0, 0] = 0.0
    return c

def write_ab(cs, fname):
    lmax = cs[0].shape[1]-1
    with open(fname, 'w') as f:
        f.write(f"{lmax}\n")
        for l in range(lmax+1):
            for m in range(l+1):
                f.write(" ".join(f"{c[0,l,m]:.17e} {c[1,l,m]:.17e}" for c in cs) + "\n")

def read_ab(text, nsets=1):
    tok = text.split()
    lmax = int(tok[0]); v = np.array(tok[1:], float).reshape(-1, 2*nsets)
    cs = [np.zeros((2, lmax+1, lmax+1)) for k in range(nsets)]
    k = 0
    for l in range(lmax+1):
        for m in range(l+1):
            for s in range(nsets):
                cs[s][:, l, m] = v[k, 2*s:2*s+2]
            k += 1
    return cs

def synth(c, lat, lon):
    lmax = c.shape[1]-1
    m = np.arange(lmax+1); phi = np.radians(lon)
    cm = np.cos(np.outer(m, phi)); sm = np.sin(np.outer(m, phi))
    out = np.zeros((len(lat), len(lon)))
    for i, la in enumerate(lat):
        p = np.array(pysh.legendre.PlmON(lmax, np.sin(np.radians(la)), csphase=-1))
        am = np.zeros(lmax+1); bm = np.zeros(lmax+1)
        for l in range(lmax+1):
            j = l*(l+1)//2
            am[:l+1] += c[0, l, :l+1]*p[j:j+l+1]
            bm[:l+1] += c[1, l, :l+1]*p[j:j+l+1]
        out[i] = am @ cm + bm @ sm
    return out

def synth_vec(cp, ct, lat, lon, pole_offset=1e-4):
    """the pole rows are evaluated pole_offset degrees from the pole"""
    lmax = cp.shape[1]-1
    m = np.arange(lmax+1); phi = np.radians(lon)
    cm = np.cos(np.outer(m, phi)); sm = np.sin(np.outer(m, phi))
    up = np.zeros((len(lat), len(lon))); ut = np.zeros_like(up)
    for i, la in enumerate(lat):
        la = np.clip(la, -90+pole_offset, 90-pole_offset)
        th = np.radians(90-la); z = np.cos(th); s = np.sin(th)
        p, dp = pysh.legendre.PlmON_d1(lmax, z, csphase=-1)
        ucp, usp, uct, ust = (np.zeros(lmax+1) for k in range(4))
        for l in range(1, lmax+1):
            j = l*(l+1)//2; mm = np.arange(l+1); k = 1/np.sqrt(l*(l+1))
            X = p[j:j+l+1]; dX = -s*dp[j:j+l+1]; Xm = mm*X/s
            Ap, Bp, At, Bt = cp[0, l, :l+1], cp[1, l, :l+1], ct[0, l, :l+1], ct[1, l, :l+1]
            uct[:l+1] += k*(Ap*dX + Bt*Xm); ust[:l+1] += k*(Bp*dX - At*Xm)
            ucp[:l+1] += k*(Bp*Xm - At*dX); usp[:l+1] += k*(-Ap*Xm - Bt*dX)
        ut[i] = uct @ cm + ust @ sm; up[i] = ucp @ cm + usp @ sm
    return up, ut

def write_grd(f, lat, lon, fname, pixel):
    dx = lon[1]-lon[0]; dy = lat[1]-lat[0]
    if pixel:
        r = [f"-R{lon[0]-dx/2}/{lon[-1]+dx/2}/{lat[0]-dy/2}/{lat[-1]+dy/2}", "-r"]
    else:
        r = [f"-R{lon[0]}/{lon[-1]}/{lat[0]}/{lat[-1]}"]
    subprocess.run(["gmt", "xyz2grd", "-ZTLd", *r, f"-I{dx}/{dy}", "-G"+fname],
                   input=np.ascontiguousarray(f[::-1]).astype(float).tobytes(), check=True)

def read_grd(fname):
    with netCDF4.Dataset(fname) as nc:
        return np.array(nc['x'][:], float), np.array(nc['y'][:], float), np.array(nc['z'][:], float)

def run(cmd, cwd, stdin=None):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, input=stdin)
    if r.returncode != 0:
        raise RuntimeError(r.stderr.decode())
    return r.stdout.decode()

def err(c, ref):
    return np.sqrt(np.sum((c-ref)**2)/np.sum(ref**2))

def compare_with_shtools_gradient(b, L, tmp):
    """shsyn gradient and toroidal output vs SHTOOLS SHCoeffs.gradient

    shsyn writes 1/sin(theta) d_phi (vec_p.grd) and d_theta (vec_t.grd,
    theta colatitude, i.e. southward); a toroidal field with coefficients
    T has u_theta = 1/sin(theta) d_phi Y and u_phi = -d_theta Y with Y
    formed from T_lm/sqrt(l(l+1)). the grids are compared away from the
    pole rows, where vector components depend on the convention
    """
    # DH2 grid of SHTOOLS with the same nodes as a shsyn grid line
    # registered global grid: 2 (lg+1) latitudes, spacing 180/(2 (lg+1))
    lg = min(g for g in (89, 179, 359, 719) if g >= L)
    dx = 180.0/(2*(lg+1))
    k = np.array([0.0] + [1/np.sqrt(l*(l+1)) for l in range(1, L+1)])
    zero = np.zeros((2, L+1, L+1))
    cases = [('gradient', rand_coeffs(L, 8), '4'),
             ('toroidal', rand_coeffs(L, 9, True), '3')]
    for lab, c, mode in cases:
        if lab == 'gradient':
            write_ab([c], os.path.join(tmp, 'g.ab'))
            g = pysh.SHCoeffs.from_array(c, normalization='ortho', csphase=-1)
        else:
            write_ab([zero, c], os.path.join(tmp, 'g.ab'))
            g = pysh.SHCoeffs.from_array(c*k[None, :, None], normalization='ortho', csphase=-1)
        run([b+'/shsyn', f'{dx:.12g}', '0', mode], tmp, open(os.path.join(tmp, 'g.ab'), 'rb').read())
        x, y, vp = read_grd(os.path.join(tmp, 'vec_p.grd'))
        x, y, vt = read_grd(os.path.join(tmp, 'vec_t.grd'))
        grad = g.gradient(grid='DH2', lmax=lg, lmax_calc=L, extend=True, radius=1.0)
        lats, lons = grad.theta.lats(), grad.theta.lons()
        ilat = [int(np.argmin(np.abs(lats - v))) for v in y]
        ilon = [int(np.argmin(np.abs(lons - v))) for v in x]
        if not (np.allclose(lats[ilat], y) and np.allclose(lons[ilon], x)):
            raise RuntimeError('grid nodes of shsyn and SHTOOLS differ')
        gt = grad.theta.data[np.ix_(ilat, ilon)]
        gp = grad.phi.data[np.ix_(ilat, ilon)]
        if lab == 'toroidal':
            gt, gp = gp, -gt          # u_theta, u_phi
        inner = np.abs(y) < 90.0 - dx/2
        et = np.max(np.abs(vt[inner]-gt[inner]))/np.max(np.abs(gt[inner]))
        ep = np.max(np.abs(vp[inner]-gp[inner]))/np.max(np.abs(gp[inner]))
        print(f"  shsyn {lab:8s} vs SHTOOLS gradient, {dx:g} deg grid: max error / max: theta {et:.1e}  phi {ep:.1e}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--bin', default='bin/' + os.uname().machine.lower())
    ap.add_argument('--lmax', type=int, default=40)
    a = ap.parse_args()
    b = os.path.abspath(a.bin); L = a.lmax
    tmp = tempfile.mkdtemp()
    print("relative RMS coefficient errors for exactly band limited, single precision grids")
    for pixel in [False, True]:
        lon = np.arange(0.5, 360, 1.0) if pixel else np.arange(0, 360.5, 1.0)
        lat = np.arange(-89.5, 90, 1.0) if pixel else np.arange(-90, 90.5, 1.0)
        reg = 'pixel' if pixel else 'grid line'
        c = rand_coeffs(L, 1)
        write_grd(synth(c, lat, lon), lat, lon, os.path.join(tmp, 's.grd'), pixel)
        for mode, lab in [('0', 'trapezoidal'), ('1', 'quadrature (default)'), ('2', 'Gauss')]:
            e = err(read_ab(run([b+'/shana', str(L), 's', mode], tmp))[0], c)
            print(f"  shana scalar, {reg:9s}, mode {mode} {lab:20s}: {e:.1e}")
        cp = rand_coeffs(L, 2, True); ct = rand_coeffs(L, 3, True)
        up, ut = synth_vec(cp, ct, lat, lon)
        write_grd(up, lat, lon, os.path.join(tmp, 'vec_p.grd'), pixel)
        write_grd(ut, lat, lon, os.path.join(tmp, 'vec_t.grd'), pixel)
        rp, rt = read_ab(run([b+'/shana', str(L), 'vec_p'], tmp), 2)
        print(f"  shana vector, {reg:9s}, default mode: poloidal {err(rp, cp):.1e} toroidal {err(rt, ct):.1e}")
    # field with power above the analysis degree
    lon = np.arange(0, 360.5, 1.0); lat = np.arange(-90, 90.5, 1.0)
    c = rand_coeffs(2*L, 4)
    write_grd(synth(c, lat, lon), lat, lon, os.path.join(tmp, 'a.grd'), False)
    for mode in ['0', '1', '2']:
        e = err(read_ab(run([b+'/shana', str(L//2), 'a', mode], tmp))[0], c[:, :L//2+1, :L//2+1])
        print(f"  shana, power up to l={2*L}, analysis to l={L//2}, mode {mode}: {e:.1e}")
    # synthesis
    c = rand_coeffs(L, 5); write_ab([c], os.path.join(tmp, 'c.ab'))
    cab = open(os.path.join(tmp, 'c.ab'), 'rb').read()
    for sm in ['0', '1']:
        run([b+'/shsyn', '1', sm, 'o'], tmp, cab)
        x, y, z = read_grd(os.path.join(tmp, 'o.grd'))
        ref = synth(c, y, x)
        print(f"  shsyn scalar, sum mode {sm}, grid {z.shape}: max error / max |f| {np.max(np.abs(z-ref))/np.max(np.abs(ref)):.1e}")
    cp = rand_coeffs(L, 6, True); ct = rand_coeffs(L, 7, True)
    write_ab([cp, ct], os.path.join(tmp, 'cv.ab'))
    cvab = open(os.path.join(tmp, 'cv.ab'), 'rb').read()
    for sm in ['0', '1']:
        run([b+'/shsyn', '1', sm, '3'], tmp, cvab)
        x, y, zp = read_grd(os.path.join(tmp, 'vec_p.grd')); x, y, zt = read_grd(os.path.join(tmp, 'vec_t.grd'))
        up, ut = synth_vec(cp, ct, y, x)
        e = max(np.max(np.abs(zp-up))/np.max(np.abs(up)), np.max(np.abs(zt-ut))/np.max(np.abs(ut)))
        print(f"  shsyn vector, sum mode {sm}, grid {zp.shape}: max error / max |u| {e:.1e}"
              + ("  (limited by the reference at the pole rows)" if sm == "0" else ""))
    # geodetic normalization of abconvert (output 1, A values, then B
    # values, one per line) vs SHTOOLS 4 pi normalization without the
    # Condon-Shortley phase
    c = rand_coeffs(L, 10)
    write_ab([c], os.path.join(tmp, 'n.ab'))
    v = np.array(run([b+'/abconvert', '1'], tmp, open(os.path.join(tmp, 'n.ab'), 'rb').read()).split(), float)
    n = (L+1)*(L+2)//2
    g = np.zeros_like(c)
    k = 0
    for l in range(L+1):
        for m in range(l+1):
            g[0, l, m] = v[k]
            g[1, l, m] = v[n+k]
            k += 1
    ref = pysh.SHCoeffs.from_array(c, normalization='ortho', csphase=-1).convert(normalization='4pi', csphase=1).coeffs
    print(f"  abconvert 1 (geodetic) vs SHTOOLS 4pi, csphase=1: max error / max {np.max(np.abs(g-ref))/np.max(np.abs(ref)):.1e}")
    # vector output vs the gradient routine of SHTOOLS
    if hasattr(pysh.SHCoeffs, 'gradient'):
        compare_with_shtools_gradient(b, L, tmp)
    else:
        print("  skipping the comparison with SHCoeffs.gradient (not in this pyshtools version)")

if __name__ == '__main__':
    main()
