#!/usr/bin/env python3
"""Rebuild the two data blocks in index.html.

  window.LVDB      a copy of one LVDB release, unmodified
  window.LVX_DIST  distance revisions and additional galaxies, each with a source

Usage:
  python tools/build_data.py --release v1.1.3 --comb comb_all.csv --yaml data_input
  python tools/build_data.py ... --check     # compare with index.html, write nothing

comb_all.csv is attached to the LVDB GitHub release; data_input/ is in the LVDB
repository at the same tag. Needs numpy, pandas, pyyaml, astropy and scipy.

Inputs kept here:
  tully2026_tableB1.csv      Table B1 of Tully et al. 2026, ApJ 1013, 181 (CC BY 4.0), distances as published
  literature_distances.csv   distances replaced by hand, with reference and reason
"""
import argparse, json, math, re, sys
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
import yaml
from astropy.coordinates import Galactocentric, SkyCoord, galactocentric_frame_defaults

HERE = Path(__file__).resolve().parent
INDEX = HERE.parent / 'index.html'
TABLES = ['dwarf_mw', 'dwarf_m31', 'dwarf_local_field', 'dwarf_local_field_distant', 'misc']
TULLY_REF = 'Tully2026ApJ..1013..181T'
TULLY_ZP = 0.05     # mag; Table B1 is this much nearer than the EDD scale most LVDB TRGB distances use
TULLY_ERR = 0.10    # mag; "distances have ~5% accuracy" (their Sec. 3.1), no per-object errors given
ADOPT_ABOVE = 0.10  # mag; smaller differences are within the stated accuracy, so the LVDB value stays
MATCH = 90 * u.arcsec

CSV_COLS = dict(  # explorer column -> comb_all.csv column
    name='name', host='host', table='table', cg='confirmed_galaxy', cr='confirmed_real', ra='ra', dec='dec', l='ll', b='bb',
    d='distance', dm='distance_modulus', dm_em='distance_modulus_em', dm_ep='distance_modulus_ep', dmeth='distance_measurement_method',
    sgx='sg_xx', sgy='sg_yy', sgz='sg_zz', d_gc='distance_gc', d_m31='distance_m31', d_lg='distance_lg', d_host='distance_host',
    M_V='M_V', M_V_em='M_V_em', M_V_ep='M_V_ep', m_v='apparent_magnitude_v', logMs='mass_stellar', logMHI='mass_HI', logMHI_ul='mass_HI_ul',
    feh='metallicity', feh_em='metallicity_em', feh_ep='metallicity_ep', feh_type='metallicity_type',
    vhel='vlos_systemic', vhel_em='vlos_systemic_em', vhel_ep='vlos_systemic_ep', sig='vlos_sigma', sig_em='vlos_sigma_em', sig_ep='vlos_sigma_ep', sig_ul='vlos_sigma_ul',
    vgsr='velocity_gsr', vlg='velocity_lg', mdyn='mass_dynamical_wolf', mdyn_em='mass_dynamical_wolf_em', mdyn_ep='mass_dynamical_wolf_ep', mdyn_ul='mass_dynamical_wolf_ul',
    rh='rhalf', rh_pc='rhalf_physical', rh_pc_em='rhalf_physical_em', rh_pc_ep='rhalf_physical_ep', rh_sph='rhalf_sph_physical',
    ell='ellipticity', pa='position_angle', mu='surface_brightness_rhalf', age='age',
    pmra='pmra', pmdec='pmdec', pmra_em='pmra_em', pmdec_em='pmdec_em', pmra_ep='pmra_ep', pmdec_ep='pmdec_ep')
REF_COLS = dict(structure='ref_structure', distance='ref_distance', m_v='ref_m_v', vlos='ref_vlos', pm='ref_proper_motion', feh='ref_metallicity_spectroscopic',
                feh_iso='ref_metallicity_isochrone', feh_phot='ref_metallicity_photometric', hi='ref_flux_HI', age='ref_age')


def num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def clean(x):
    if x is None or x is pd.NA or (isinstance(x, float) and not math.isfinite(x)):
        return None
    if isinstance(x, np.generic):
        x = x.item()
    return clean(x) if isinstance(x, float) and not math.isfinite(x) else x


def rnd(x, n):
    return round(float(x), n) if num(x) else None


def read_blocks():
    """The data currently in index.html: {name: (dict, start, end)}."""
    s = INDEX.read_text()
    out = {}
    for name in ('LVDB', 'LVX_DIST'):
        tag = f'window.{name}='
        if tag in s:
            i = s.index(tag) + len(tag)
            d, n = json.JSONDecoder().raw_decode(s[i:])
            out[name] = (d, i, i + n)
    return s, out


def lvdb_block(args, old):
    comb = pd.read_csv(args.comb, low_memory=False).copy()
    comb = comb[comb.table.isin(TABLES)]
    comb = comb.assign(t=comb.table.map(TABLES.index)).sort_values('t', kind='stable').reset_index(drop=True)
    keys = list(comb.key)
    col = {c: [clean(x) for x in comb[o].astype(object)] for c, o in CSV_COLS.items()}
    n = len(keys)
    for c in ('d_em', 'd_ep', 'fgas', 'fgas_ul', 'ml', 'ml_ul', 'bv', 'vi', 'ebv', 'w50', 'vrot_hi', 'vrot_star', 'sig_hi', 'tau50', 'tau50_em', 'tau50_ep',
              'tau90', 'tau90_em', 'tau90_ep', 'gasz', 'year', 'type', 'lvg', 'imp'):
        col[c] = [None] * n
    col['other'], col['refs'], col['refs_x'] = [[] for _ in range(n)], [None] * n, [None] * n
    old_i = {k: i for i, k in enumerate(old['cols']['key'])}
    for i, k in enumerate(keys):
        y = yaml.load((Path(args.yaml) / f'{k}.yaml').read_text(), Loader=yaml.CSafeLoader)
        sec = lambda s: y.get(s) or {}
        nd, mv, hi, sfh, gz = sec('name_discovery'), sec('m_v'), sec('flux_HI'), sec('star_formation_history'), sec('gas_phase_metallicity')
        g = lambda s, q: clean(s.get(q))
        B, V, I = g(mv, 'apparent_magnitude_b'), g(mv, 'apparent_magnitude_v'), g(mv, 'apparent_magnitude_i')
        put = dict(bv=rnd(B - V, 3) if num(B) and num(V) else None, vi=rnd(V - I, 3) if num(V) and num(I) else None, ebv=g(mv, 'mean_ebv'),
                   w50=g(hi, 'HI_line_width_50'), vrot_hi=g(hi, 'vrot_HI'), vrot_star=g(sec('velocity'), 'vlos_rotation'), sig_hi=g(hi, 'sigma_HI'),
                   gasz=g(gz, 'gas_phase_metallicity'), year=g(nd, 'discovery_year') or None, type=g(nd, 'type'), lvg=g(nd, 'name_lvg'),
                   **{f't{a[1:]}': g(sfh, b) for a, b in (('tau50', 'tau_50'), ('tau50_em', 'tau_50_em'), ('tau50_ep', 'tau_50_ep'), ('tau90', 'tau_90'), ('tau90_em', 'tau_90_em'), ('tau90_ep', 'tau_90_ep'))})
        for c, v in put.items():
            col[c][i] = v
        lst = lambda v: [str(x) for x in (v if isinstance(v, list) else [v]) if x is not None]
        col['other'][i] = lst(nd.get('other_name'))
        col['refs'][i] = {a: clean(comb.at[i, b]) for a, b in REF_COLS.items()}
        col['refs_x'][i] = dict(sfh=g(sfh, 'ref_star_formation_history'), gas_z=g(gz, 'ref_gas_phase_metallicity'), hi_kin=g(hi, 'ref_HI_kinematics'), discovery=lst(nd.get('ref_discovery')))
        # distance errors from the modulus errors; none for distances taken from a host
        dm, em, ep = col['dm'][i], col['dm_em'][i], col['dm_ep'][i]
        if col['dmeth'][i] != 'host' and num(dm) and num(em) and num(ep) and em > 0 and ep > 0:
            col['d_em'][i] = rnd(10 ** (dm / 5 - 2) - 10 ** ((dm - em) / 5 - 2), 3)
            col['d_ep'][i] = rnd(10 ** ((dm + ep) / 5 - 2) - 10 ** (dm / 5 - 2), 3)
        if k == 'mw':
            # drawn at the Galactic centre (l = b = 0), not at the LVDB entry for Sgr A*
            for c in ('ra', 'dec', 'd', 'l', 'b', 'd_gc', 'd_lg', 'd_m31', 'sgx', 'sgy', 'sgz'):
                col[c][i] = old['cols'][c][old_i['mw']]
        # values the LVDB does not have, imputed by hand; carried over and rescaled if the distance moved
        j = old_i.get(k); imp = old['cols']['imp'][j] if j is not None else None
        if imp:
            keep = {c: v for c, v in imp.items() if c == 'fgas' or col[c][i] is None}
            f2 = 2 * math.log10(col['d'][i] / old['cols']['d'][j])
            for c in keep:
                if c != 'fgas': col[c][i] = rnd(old['cols'][c][j] + (f2 if c == 'logMHI' else 0), 3)
            if set(keep) - {'fgas'}: col['imp'][i] = keep
        Ms, MHI, MHIu = col['logMs'][i], col['logMHI'][i], col['logMHI_ul'][i]
        if num(Ms) and num(MHI): col['fgas'][i] = rnd(MHI - Ms, 3)
        elif num(Ms) and num(MHIu): col['fgas_ul'][i] = rnd(MHIu - Ms, 3)
        if num(col['M_V'][i]):
            logL = -0.4 * (col['M_V'][i] - 4.83)
            for a, b in (('ml', 'mdyn'), ('ml_ul', 'mdyn_ul')):
                if num(col[b][i]): col[a][i] = rnd(col[b][i] - logL + math.log10(2), 3)
    order = [c for c in old['cols'] if c != 'key']
    assert set(order) == set(col), set(order) ^ set(col)
    meta = {**old['meta'], 'release': args.release, 'n': n}
    return {'meta': meta, 'cols': {'key': keys, **{c: col[c] for c in order}}}


def velocities(ra, dec, d_kpc, v):
    """v_GSR and v_LG with the LVDB code's conventions."""
    galactocentric_frame_defaults.set('latest')
    c = SkyCoord(ra * u.deg, dec * u.deg)
    unit = c.galactic.cartesian
    vsun = Galactocentric().galcen_v_sun.to_cartesian()
    l, b, l0, b0 = c.galactic.l.rad, c.galactic.b.rad, math.radians(93), math.radians(-4)
    return v + vsun.dot(unit).to_value(u.km / u.s), v + 316 * (math.sin(b) * math.sin(b0) + math.cos(b) * math.cos(b0) * math.cos(l - l0))


def tidy(name):
    """Table B1 names, spaced the way the LVDB spaces them."""
    name = re.sub(r'^(NGC|IC|UGC|DDO|KKH|KK|AGC)\s*0*(\d)', r'\1 \2', name)
    name = re.sub(r'^(ESO|MCG|KUG)(?=[-+\d])', r'\1 ', name)
    name = re.sub(r'^(6dF|SDSS)(?=J)', r'\1 ', name)
    return name.replace('OrionDwarf', 'Orion Dwarf')


def dist_block(lv):
    C = lv['cols']; ix = {k: i for i, k in enumerate(C['key'])}
    T = pd.read_csv(HERE / 'tully2026_tableB1.csv')
    T['name'] = T.name.fillna('')
    lc, tc = SkyCoord(C['ra'] * u.deg, C['dec'] * u.deg), SkyCoord(T.ra.values * u.deg, T.dec.values * u.deg)
    near, sep, _ = tc.match_to_catalog_sky(lc)
    hit = sep < MATCH
    assert len(set(near[hit])) == hit.sum(), 'two Tully galaxies matched one LVDB galaxy'
    dm_t = 5 * np.log10(T.d.values) + 25 + TULLY_ZP
    key_of = {int(p): C['key'][j] if h else f'tully_pgc_{int(p):07d}' for p, j, h in zip(T.pgc, near, hit)}
    tully, revise, add = {}, {}, []
    for r, j, h, dm in zip(T.itertuples(), near, hit, dm_t):
        if h:
            k = C['key'][j]; tully[k] = [r.d, int(r.trgb)]
            if r.trgb and abs(dm - C['dm'][j]) > ADOPT_ABOVE:
                revise[k] = dict(dm=rnd(dm, 3), e=TULLY_ERR, meth='trgb', ref=TULLY_REF, src='Tully+2026')
            continue
        gsr = lg = None
        if r.vh != 0:                         # 0 is a placeholder in Table B1
            gsr, lg = (rnd(x, 2) for x in velocities(r.ra, r.dec, 10 ** (dm / 5 - 2), r.vh))
        host = key_of.get(int(r.pgc1)) if r.ps == 2 else None
        name = tidy(r.name) or f'PGC {r.pgc}'
        note = '' if r.trgb else 'Not a TRGB distance; the method is not given in the table.'
        if r.pgc == 41326:
            note = 'The same table puts its interacting partner NGC 4490 at 6.92 Mpc, so one of the two distances is doubtful.'
        add.append(dict(key=key_of[int(r.pgc)], name=name, host=host, ra=rnd(r.ra, 6), dec=rnd(r.dec, 6), dm=rnd(dm, 3), e=TULLY_ERR if r.trgb else None,
                        meth='trgb' if r.trgb else None, vhel=float(r.vh) if r.vh else None, vgsr=gsr, vlg=lg, logMs=rnd(r.logMs + 0.4 * TULLY_ZP, 2),
                        d_pub=r.d, trgb=int(r.trgb), other=[f'PGC {r.pgc}'] if r.name else [], note=note))
    for r in pd.read_csv(HERE / 'literature_distances.csv', dtype={'dm': float}).itertuples():
        assert r.key in ix, r.key
        if r.method == 'host':
            assert r.follow in ix, r.follow
            revise[r.key] = dict(meth='host', follow=r.follow, src='follows ' + C['name'][ix[r.follow]], note=r.note)
        else:
            revise[r.key] = dict(dm=r.dm, e=r.err, meth=r.method, ref=r.ref, src='literature', note=r.note)
    return dict(zp=TULLY_ZP, ref=TULLY_REF, revise=revise, tully=tully, add=add)


def compare(new, old, tol=6e-3):
    a, b = new['cols'], old['cols']; bad = {}
    if a['key'] != b['key']:
        sys.exit(f"different galaxies: +{sorted(set(a['key']) - set(b['key']))[:9]} -{sorted(set(b['key']) - set(a['key']))[:9]}")
    for c in b:
        w = [(k, x, y) for k, x, y in zip(a['key'], a[c], b[c]) if not (x == y or (num(x) and num(y) and abs(x - y) <= tol * max(1, abs(y) * 1e-2)))]
        if w: bad[c] = w
    return bad


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--release', required=True); p.add_argument('--comb', required=True); p.add_argument('--yaml', required=True)
    p.add_argument('--check', action='store_true')
    args = p.parse_args()
    s, blocks = read_blocks(); old, i0, i1 = blocks['LVDB']
    lv = lvdb_block(args, old)
    if args.check:
        bad = compare(lv, old)
        for c, w in bad.items(): print(f'{c}: {len(w)} differ, e.g. {w[:4]}')
        print('identical' if not bad else f'{len(bad)} columns differ', f"({len(lv['cols']['key'])} galaxies)")
        return
    dist = dist_block(lv); dump = lambda d: json.dumps(d, separators=(',', ':'), ensure_ascii=False)
    if 'LVX_DIST' in blocks:
        _, j0, j1 = blocks['LVX_DIST']; s = s[:i0] + dump(lv) + s[i1:j0] + dump(dist) + s[j1:]
    else:
        s = s[:i0] + dump(lv) + ';window.LVX_DIST=' + dump(dist) + s[i1:]
    INDEX.write_text(s)
    print(f"LVDB {args.release}: {lv['meta']['n']} galaxies; {len(dist['revise'])} revised, {len(dist['add'])} added, {len(dist['tully'])} in both")


if __name__ == '__main__':
    main()
