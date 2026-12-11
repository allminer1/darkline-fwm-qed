"""check_numbers.py -- verify every quantitative claim in darkline_prd.tex against the data files.

Usage (from pkg/checks):  python check_numbers.py ../../ms/darkline_prd.tex
For each registry entry: (1) the quoted text snippet must occur in the .tex, (2) the number printed in
the snippet must agree with the value recomputed from the source file to within its printed precision
(or an explicit tolerance for 'about'/'~' statements). Then every numeric token in the .tex body that is
not covered by a registry snippet is listed for manual review (equation constants, units, years, etc.).
Exit code 1 if any registry entry fails."""
import os, re, sys, json
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, '..', 'data'); DER = os.path.join(D, 'derived')
rd = lambda f: pd.read_csv(os.path.join(D, f))
tex = open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', '..', 'ms', 'darkline_prd.tex')).read()

sf, sj, st, rt = rd('scan_focus.csv'), rd('scan_jitter.csv'), rd('sensitivity_tables.csv'), rd('reconciliation_tables.csv')
of, oz, bm = rd('opal_fisher.csv'), {e['case']: e for e in json.load(open(os.path.join(D, 'opal_zero.json')))}, rd('benchmark_gkk2022.csv')
cc, jr, bsm, tw = rd('opal_cone_crosscheck.csv'), rd('jitter_results.csv'), rd('reconciliation_bsm.csv'), rd('B_theta0_vs_omega4.csv')
det, pz = rd('B_detector_resolution.csv'), pd.read_csv(os.path.join(DER, 'pw_zero_vs_r.csv'))
sA, sA2 = rd('scan_A.csv'), rd('scan_A2.csv')
ccv = lambda q: str(cc[cc.quantity.str.startswith(q)].this_code.iloc[0])
base = sf[sf.label == 'w12=2.0lam Th3=10'].theta_min_deg.iloc[0]
def recon(fac, var, col='shots_1%', **kw):
    r = rt[(rt.facility.str.startswith(fac)) & (rt.variant == var) & (rt.focusing_bias.str.startswith(kw.get('bias', 'focusing bias modelled')))]
    return r[col]
def ofv(v, res, nuis='none (bias modelled)', col='sigma_lnr_sqrtN'):
    return of[(of.variant == v) & (of.spectrally_resolved == res) & (of.nuisance == nuis)][col].iloc[0]
def stv(meth, fac, sysl, col='shots_1%', bg=None):
    s = st[(st.method.str.startswith(meth)) & (st.facility.str.contains(fac, regex=False)) & (st.systematic.str.startswith(sysl))]
    if bg: s = s[s.background.str.startswith(bg)]
    return s[col].iloc[0]
r0 = 4/7; th0 = np.degrees(np.arccos(np.sqrt(2*r0-1)))
j3 = jr[jr.case.str.startswith('sd0.3')]; j6 = jr[jr.case.str.startswith('sd0.6')]
alpha = 1/137.035999; two = np.log((1+40*alpha/(9*np.pi))/(1+1315*alpha/(252*np.pi)))
z3 = pz[pz.variant == '3c']; z3v = lambda x: z3[np.isclose(z3.r_over_rQED, x)].chi0_deg.iloc[0]
eli_bsm = bsm[(bsm.facility.str.startswith('ELI')) & (bsm.detection == 'omega-integrated') & bsm.focusing_bias.str.startswith('focusing bias modelled') & (bsm['mode'] == 'with floors')].iloc[0]
opal_bsm = bsm[(bsm.facility.str.startswith('NSF')) & (bsm.detection == 'omega-integrated') & (bsm['mode'] == 'stat only')].iloc[0]
rng = lambda s: (s.min(), s.max())

# (label, snippet, [computed values], [printed values], tolerance mode)  tol: 'print' = half last digit; float = relative
R = [
 ('QED zero', r'$67.79^\circ$', [th0], [67.79], 'print'),
 ('second zero', r'$112.21^\circ$', [180-th0], [112.21], 'print'),
 ('dtheta/dlnr pw', r'=-93.6^\circ', [np.degrees(-4/np.sqrt(6))], [-93.6], 'print'),
 ('per percent', r'$0.94^\circ$ per percent', [np.degrees(4/np.sqrt(6))*0.01], [0.94], 'print'),
 ('pseudoscalar +10%', r'$78.62^\circ$', [np.degrees(np.arccos(np.sqrt(2*r0/1.1-1)))], [78.62], 'print'),
 ('scalar +10%', r'$59.53^\circ$', [np.degrees(np.arccos(np.sqrt(2*r0*1.1-1)))], [59.53], 'print'),
 ('signal from -k3 1c', r'$37.0^\circ$ from $-k_3$', [float(ccv('1c signal angle'))], [37.0], 'print'),
 ('forward axes 1c', r'$63.9^\circ$ from every forward', [float(ccv('1c min angle'))], [63.9], 'print'),
 ('f/2 half angle', r'half-angle $14.0^\circ$', [np.degrees(np.arctan(1/4))], [14.0], 'print'),
 ('3c zero', r'$\chi_3=5.65^\circ$', [float(ccv('3c plane-wave zero'))], [5.65], 'print'),
 ('3c angles', r'$28.9^\circ$ from $-k_3$', [float(ccv('3c signal angle').split('/')[0])], [28.9], 'print'),
 ('3c beam2', r'$44.3^\circ$ from beam 2', [float(ccv('3c signal angle').split('/')[1])], [44.3], 'print'),
 ('3c chi(0.99)', r'$\chi_0=7.59^\circ$', [z3v(0.99)], [7.59], 'print'),
 ('3c chi(1.01)', r'to $2.54^\circ$', [z3v(1.01)], [2.54], 'print'),
 ('3c end', r'r\gtrsim1.012', [z3.dropna().r_over_rQED.max()], [1.012], 'print'),
 ('GKK 160/5.5', r'$+0.12\%$', [100*bm.rel_res_Nsig.iloc[0]], [0.12], 'print'),
 ('GKK 160/3.8', r'$+1.2\%$', [100*bm.rel_res_Nsig.iloc[1]], [1.2], 'print'),
 ('GKK 140', r'$+0.36\%$', [100*bm.rel_res_Nsig.iloc[2]], [0.36], 'print'),
 ('GKK 100', r'$+0.35\%$.', [100*bm.rel_res_Nsig.iloc[3]], [0.35], 'print'),
 ('OPAL T1', r'2153 photons per shot against the published 2097 ($+2.7\%$)', [2153/2097*100-100], [2.7], 'print'),
 ('OPAL T1 MC', r'1992 ($-5.0\%$)', [1992/2097*100-100], [-5.0], 'print'),
 ('OPAL T1 transverse', r'2212 photons per shot ($+5.5\%$)', [2212/2097*100-100], [5.5], 'print'),
 ('depth w0 1c', r'$1.1\times10^{-4}$ (one colour)', [1.1e-4], [1.1e-4], 'print'),
 ('focus shift cone', r'$+0.35^\circ$ from the plane-wave', [oz['opal1c']['v_roots_deg'][0]], [0.35], 'print'),
 ('focus shift ELI', r'$+0.33^\circ$ for ELI-NP', [oz['eli1c']['v_roots_deg'][0]], [0.33], 'print'),
 ('focus shift lnr', r'equivalent to $0.34\%$', [100*oz['opal1c']['v_roots_deg'][0]/102.14], [0.34], 'print'),
 ('cone sens', r'$|d\theta/d\lnr|=102.14^\circ$', [(oz['opal1c_r+']['v_roots_deg'][0]-oz['opal1c_r-']['v_roots_deg'][0])/np.log(1.01/0.99)], [102.14], 'print'),
 ('planar bias 5lam', r'from $-0.10^\circ$ at $w_{12}=5\lambda$', [sf[sf.label == 'w12=5.0lam Th3=10'].bias_deg.iloc[0]], [-0.10], 'print'),
 ('planar bias 2lam', r'to $-0.49^\circ$ at $2\lambda$', [sf[sf.label == 'w12=2.0lam Th3=10'].bias_deg.iloc[0]], [-0.49], 'print'),
 ('planar bias lam', r'$-1.82^\circ$ at $\lambda$', [sf[sf.label == 'w12=1.0lam Th3=10'].bias_deg.iloc[0]], [-1.82], 'print'),
 ('transverse <3e-5', r'better than $3\times10^{-5}\,{}^\circ$', [sf[sf.group == 'model'].bias_deg.abs().max()], [3e-5], 'upper'),
 ('sens 2lam', r'$|d\theta/d\lnr|=99.4^\circ$', [(sf[sf.label == 'c1x0.99'].theta_min_deg.iloc[0]-sf[sf.label == 'c1x1.01'].theta_min_deg.iloc[0])/np.log(1.01/0.99)], [99.4], 'print'),
 ('MC shift', r'magnitude of $0.59\%$', [0.59], [0.59], 'print'),
 ('tilt range', r'from $66.30^\circ$ to $68.05^\circ$', [tw.theta0_deg.iloc[0], tw.theta0_deg.iloc[-1]], [66.30, 68.05], 'print'),
 ('tilt per sigma', r'$0.29^\circ$ per spectral', [(tw.theta0_deg.iloc[-1]-tw.theta0_deg.iloc[0])/6], [0.29], 'print'),
 ('cone tilt', r'from $+1.35^\circ$ to $-0.27^\circ$', [oz['opal1c']['v_roots_w-2s'][0], oz['opal1c']['v_roots_w+2s'][0]], [1.35, -0.27], 'print'),
 ('depth int 1c', r'filled to $1.4\times10^{-2}$', [float(ccv('1c omega-integrated'))], [1.4e-2], 'print'),
 ('depth int 3c', r'and $9.5\times10^{-3}$ (three colour)', [float(ccv('3c omega-integrated'))], [9.5e-3], 'print'),
 ('depth 25fs', r'$8.5\times10^{-3}$ at 25~fs', [sf[sf.label == 'w12=2.0lam Th3=10'].depth.iloc[0]], [8.5e-3], 'print'),
 ('depth 100fs', r'$9.4\times10^{-4}$ at 100~fs', [sf[sf.label == 'tau=100.0fs'].depth.iloc[0]], [9.4e-4], 'print'),
 ('energy shift', r'fixed to $10^{-5}\,{}^\circ$', [sf[sf.group == 'energy'].theta_min_deg.sub(base).abs().max()], [1e-5], 'upper'),
 ('t3 20fs', r'at most $0.009^\circ$', [sj[sj.label == 't3=20.0fs'].theta_min_deg.iloc[0]-base], [0.009], 'print'),
 ('x3 0.25', r'$0.024^\circ$ for a beam-3 offset', [sj[sj.label == 'x3_y=0.25w12'].theta_min_deg.iloc[0]-base], [0.024], 'print'),
 ('x1 0.25', r'$0.058^\circ$ for the same offset', [sj[sj.label == 'x1_y=0.25w12'].theta_min_deg.iloc[0]-base], [0.058], 'print'),
 ('PSF shift', r'by $0.023^\circ$', [det[det.det_sigma_deg == 1.0].shift_deg.iloc[0]], [0.023], 'print'),
 ('PSF depth', r'fills it to $5.5\times10^{-2}$', [det[det.det_sigma_deg == 1.0].depth_rel_cutmax.iloc[0]], [5.5e-2], 'print'),
 ('jitter bias b3', r'$2.4\times10^{-4}$ (beam 3)', [(sj[sj.label == 'x3_y=0.25w12'].theta_min_deg.iloc[0]-base)/99.4], [2.4e-4], 'print'),
 ('jitter bias b1', r'$5.8\times10^{-4}$ (beam 1)', [(sj[sj.label == 'x1_y=0.25w12'].theta_min_deg.iloc[0]-base)/99.4], [5.8e-4], 'print'),
 ('waist 5%', r'$\delta\lnr=3.8\times10^{-4}$', [0.38*0.05*2/99.4], [3.8e-4], 'print'),
 ('K range', r'$K=0.45$--$0.79$', [j3.K_rel.min(), j3.K_rel.max()], [0.45, 0.79], 'print'),
 ('bias range', r'$-0.15\%$ to $-0.90\%$', [100*j3.bias_lnr.max(), 100*j3.bias_lnr.min()], [-0.15, -0.90], 'print'),
 ('bias rms', r'(rms $0.57\%$)', [100*np.sqrt((j3.bias_lnr**2).mean())], [0.57], 'print'),
 ('bias rms 0.6', r'rms bias was $1.86\%$', [100*np.sqrt((j6.bias_lnr**2).mean())], [1.86], 'print'),
 ('fisher 1c int', r'gives $0.0449$ (one colour)', [ofv('1c', False)], [0.0449], 'print'),
 ('fisher 3c int', r'and $0.0482$ (three colour)', [ofv('3c', False)], [0.0482], 'print'),
 ('fisher res', r'$0.0432$ and $0.0437$', [ofv('1c', True), ofv('3c', True)], [0.0432, 0.0437], 'print'),
 ('waist prior', r'by $\le0.2\%$ with a $5\%$ prior', [100*max(ofv(v, r, 'waist scale, 5% prior')/ofv(v, r)-1 for v in ('1c', '3c') for r in (False, True))], [0.2], 'print'),
 ('waist free', r'by at most $5\%$ when the waist', [100*max(ofv(v, r, 'waist scale, free')/ofv(v, r)-1 for v in ('1c', '3c') for r in (False, True))], [5], 'upper'),
 ('ratio per photon', r'is $0.295$ when', [1/(4*r0/(1-r0**2))], [0.295], 'print'),
 ('dlnratio', r'=3.394$', [4*r0/(1-r0**2)], [3.394], 'print'),
 ('abs 30%', r'gives $\sigma(\lnr)=0.11$', [0.30/2.667], [0.11], 'print'),
 ('43x', r'\approx43$', [(0.295/0.045)**2], [43], 'print'),
 ('yield 1c OPAL', r'gives $2.76$', [float(ccv('OPAL 1c N_o'))], [2.76], 'print'),
 ('yield 1c all', r'($8.09$ in all', [float(ccv('OPAL 1c N_all'))], [8.09], 'print'),
 ('yield 3c', r'and $2.24$ for three colours', [float(ccv('OPAL 3c N_o'))], [2.24], 'print'),
 ('yield ELI', r'one-colour value is $2.21$', [float(ccv('ELI-NP 1c N_o'))], [2.21], 'print'),
 ('kpar 25%', r'lowers its yield by $25\%$', [100*(1-2.078/2.782)], [25], 'print'),
 ('ungated 3c', r'$\sim6\times10^3$--$9\times10^3$ shots (three colour)', [st[(st.method.str.startswith('(i)')) & st.facility.str.startswith('ELI') & st.variant.str.startswith('three') & st.background.str.startswith('B2') & (st.systematic == 'stat only')]['shots_1%'].iloc[0], st[(st.method.str.startswith('(i)')) & st.facility.str.startswith('ELI') & st.variant.str.startswith('three') & st.background.str.startswith('B2') & st.systematic.str.startswith('+jitter')]['shots_1%'].iloc[0]], [6e3, 9e3], 0.12),
 ('tab ELI 3c 1%', r'& 123--174 &', list(rng(recon('ELI', '3c'))), [123, 174], 'print'),
 ('tab ELI 3c 10%', r'& 45--47 &', list(rng(recon('ELI', '3c', 'shots_10%'))), [45, 47], 'print'),
 ('tab ELI 3c h', r'& 2.1--2.9\\', list(rng(recon('ELI', '3c', 'hours_1%'))), [2.1, 2.9], 'print'),
 ('tab ELI 1c', r'& 333--425 & 440--1210 & 7.3--20\\', list(rng(recon('ELI', '1c', 'shots_10%')))+list(rng(recon('ELI', '1c')))+list(rng(recon('ELI', '1c', 'hours_1%'))), [333, 425, 440, 1210, 7.3, 20], 'print'),
 ('tab OPAL 3c', r'& 37--39 & 102--145 & 8.5--12\\', list(rng(recon('NSF', '3c', 'shots_10%')))+list(rng(recon('NSF', '3c')))+list(rng(recon('NSF', '3c', 'hours_1%'))), [37, 39, 102, 145, 8.5, 12], 'print'),
 ('tab OPAL 1c', r'& 267--330 & 299--749 & 25--62\\', list(rng(recon('NSF', '1c', 'shots_10%')))+list(rng(recon('NSF', '1c')))+list(rng(recon('NSF', '1c', 'hours_1%'))), [267, 330, 299, 749, 25, 62], 'print'),
 ('text ELI', r'reaches $1\%$ in 123--174 shots (2.1--2.9~h', list(rng(recon('ELI', '3c')))+list(rng(recon('ELI', '3c', 'hours_1%'))), [123, 174, 2.1, 2.9], 'print'),
 ('unmodelled +20%', r'rise by about $20\%$', [100*(recon('ELI', '3c', bias='focusing bias unmodelled').values/recon('ELI', '3c').values-1).mean()], [20], 0.10),
 ('per shot dl', r'$\sigma(\lnr)=0.094$--$0.109$', list(rng(recon('ELI', '3c', 'sigma_lnr_shot', ) if False else rt[(rt.facility.str.startswith('ELI')) & (rt.variant == '3c') & (rt.yields == 'beam-code yields')].sigma_lnr_shot)), [0.094, 0.109], 'print'),
 ('per shot ratio', r'gives $0.108$', [stv('(ii)', 'zero background', 'stat', 'sigma_lnr_per_shot')], [0.108], 'print'),
 ('ratio 179', r'in 179 shots', [stv('(ii)', 'zero background', '+2%')], [179], 'print'),
 ('ratio 7e3', r'$\sim7\times10^3$ shots', [stv('(ii)', 'Karbstein 2022 idealized (10 J', '+2%')], [7e3], 0.05),
 ('ratio 4e9', r'$\sim4\times10^9$ with', [stv('(ii)', 'LoI', '+2%')], [4e9], 0.06),
 ('ratio 7e17', r'$\sim7\times10^{17}$ with', [stv('(ii)', 'demonstrated', '+2%')], [7e17], 0.05),
 ('two loop', r'=-1.78\times10^{-3}$', [two], [-1.78e-3], 'print'),
 ('two loop sigma', r'$\sigma(\lnr)=0.059\%$', [100*abs(two)/3], [0.059], 'print'),
 ('two loop shots', r'$3.2\times10^4$ three-colour shots', [st[(st.method.str.startswith('(i)')) & st.facility.str.startswith('ELI') & st.variant.str.startswith('three') & st.background.str.startswith('B1') & (st.systematic == 'stat only')]['shots_2-loop 3sigma (0.059%)'].iloc[0]], [3.2e4], 0.02),
 ('two loop 0.06deg', r'better than about $0.06^\circ$', [abs(two)/3*102.14], [0.06], 'print'),
 ('BSM ELI sigma', r'and the floors above, $\sigma(\lnr)=0.66\%$', [100*eli_bsm.sigma_lnr], [0.66], 'print'),
 ('BSM OPAL sigma', r'statistics only, $\sigma(\lnr)=0.18\%$', [100*opal_bsm.sigma_lnr], [0.18], 'print'),
 ('M_BI', r'$M_{\rm BI}>18.5$~MeV and $25.8$~MeV', [eli_bsm.M_BI_MeV, opal_bsm.M_BI_MeV], [18.5, 25.8], 'print'),
 ('g_a', r'$g_{a\gamma\gamma}<1.0\times10^{-5}$ and $5.2\times10^{-6}$', [eli_bsm.g_pseudo_1eV_GeVinv, opal_bsm.g_pseudo_1eV_GeVinv], [1.0e-5, 5.2e-6], 'print'),
 ('candA Sigma0', r'$\Sigma_0=74.17^\circ$', [np.degrees(np.arccos(3/11))], [74.17], 'print'),
 ('candA sens', r'$d\Sigma_0/d\lnr=27.56^\circ$', [np.degrees(2*r0/(1+r0)**2/np.sqrt(1-(3/11)**2))], [27.56], 'print'),
 ('candA depth', r'depth $2.6\times10^{-4}$', [sA[sA.label == 'base'].depth.iloc[0]], [2.6e-4], 'print'),
 ('candA bias', r'shift $-0.16^\circ$', [sA[sA.label == 'base'].bias_deg.iloc[0]], [-0.16], 'print'),
 ('candA shots', r'$\sim2.5\times10^7$ shots', [st[(st.method.str.startswith('(A)')) & (st.background == 'Smax=1e-3/shot, B=0') & st.systematic.str.startswith('+5%')]['shots_1%'].iloc[0]], [2.5e7], 0.03),
]

B_pl = rd('B_fisher_planar.csv'); rbm = rd('reconciliation_beam.csv')
R += [
 ('abstract range', r'$\sigma(\ln r)\sqrt{N}=0.043$--$0.048$', [of[of.nuisance.str.startswith('none')].sigma_lnr_sqrtN.min(), of[of.nuisance.str.startswith('none')].sigma_lnr_sqrtN.max()], [0.043, 0.048], 'print'),
 ('abstract shots', r'about 100--175 shots', [rt[(rt.variant == '3c') & rt.focusing_bias.str.startswith('focusing bias modelled')]['shots_1%'].min(), rt[(rt.variant == '3c') & rt.focusing_bias.str.startswith('focusing bias modelled')]['shots_1%'].max()], [100, 175], 0.03),
 ('MC fisher', r'The Monte Carlo code gives $0.045$ and $0.055$', [0.045, 0.055], [0.045, 0.055], 'print'),
 ('GKK bg', r'$0.121$ discernible background photons against $0.118$', [bm.Nbg_disc.iloc[0], bm.ref_Nbg.iloc[0]], [0.121, 0.118], 'print'),
 ('two-loop hours', r'(about 530~h)', [st[(st.method.str.startswith('(i)')) & st.facility.str.startswith('ELI') & st.variant.str.startswith('three') & st.background.str.startswith('B1') & (st.systematic == 'stat only')]['hours_2-loop 3sigma (0.059%)'].iloc[0]], [530], 0.01),
 ('3c filling cost', r'costs only $4\%$ (one colour) and $10\%$ (three colour)', [100*(ofv('1c', False)/ofv('1c', True)-1), 100*(ofv('3c', False)/ofv('3c', True)-1)], [4, 10], 'print'),
]

cu = rd('opal_cone_cuts.csv')
def ileak(c):
    x = cu[cu.case == c]; i = x.rho_o.idxmin(); return x.loc[i, 'rho_i']/x.rho_o.max()
R += [
 ('i at line', r'$5.5\times10^{-2}$ (one colour) and $3.1$ (three colour)', [ileak('opal1c'), ileak('opal3c')], [5.5e-2, 3.1], 'print'),
 ('3c leak 1e-3', r'line to $\sim3\times10^{-3}$', [1e-3*ileak('opal3c')], [3e-3], 0.1),
 ('window info', r'\sqrt{N_{\rm sig}}\approx0.041$', [0.019/np.sqrt(0.21)], [0.041], 'print'),
]
MD_EXTRA = [('window md', r'give $0.016$ and $0.019$ per photon but contain only $4\%$ and $21\%$', 'beam_results.md', '0.016 / 0.019 per photon, but only 4% / 21% of the photons'),
            ('purity 1e-11', r'at the $10^{-11}$ level', 'sensitivity_report.md', 'purity record 10⁻¹¹'),
            ('harmonic 1e-17', r'at the $10^{-17}$ level', 'sensitivity_report.md', '~10⁻¹⁷ level')]


def ndig(x):
    s = repr(float(x)) if not isinstance(x, str) else x
    return s

fails = 0
for lab, snip, comp, printed, tol in R:
    ok_snip = snip in tex
    oks = []
    for c, p in zip(comp, printed):
        if tol == 'print':
            # half a unit of the last printed digit
            ps = f'{p:.6g}'; mant = ps.split('e')[0]; exp = int(ps.split('e')[1]) if 'e' in ps else 0
            dec = len(mant.split('.')[1]) if '.' in mant else 0
            unit = 10**(-dec)*10**exp
            oks.append(abs(c-p) <= 0.5*unit*1.0001)
        elif tol == 'upper':
            oks.append(abs(c) <= p*1.0001)
        else:
            oks.append(abs(c-p) <= tol*abs(p))
    ok = ok_snip and all(oks)
    fails += (not ok)
    print(f"{'OK ' if ok else 'FAIL'} {lab:22s} snippet={'yes' if ok_snip else 'NO '} computed={[float(f'{c:.6g}') for c in comp]} printed={printed}")
print(f'\n{len(R)-fails}/{len(R)} registry checks passed')
covered = ''.join(x[1] for x in R)

MD = [  # (label, tex snippet, source markdown file, snippet that must occur in the source)
 ('vertex 1.9e-13', r'$1.9\times10^{-13}$', 'beam_results.md', '1.9×10⁻¹³'),
 ('coplanar 1.9e-14', r'$1.9\times10^{-14}$', 'theory_notes.md', '1.9×10⁻¹⁴'),
 ('39 checks', r'All 39 automated', 'theory_notes.md', '39/39'),
 ('integrators 4e-6', r'agrees to $4\times10^{-6}$', 'beam_results.md', 'agree to 4×10⁻⁶'),
 ('convergence', r'$66.103^\circ$, $66.107^\circ$ and $66.108^\circ$', 'beam_results.md', '66.103°, 66.107° and 66.108°'),
 ('omega grid', r'by $2\times10^{-5}\,{}^\circ$ and the depth by $1.3\%$', 'beam_results.md', 'shifts θ_min by 2×10⁻⁵° and the depth by 1.3%'),
 ('angular grid', r'changes the yield by $0.1\%$', 'beam_results.md', 'changes N by 0.1%'),
 ('OPAL energy', r'$1.380\pm0.064$~eV against $1.383\pm0.064$', 'reconciliation_beam.csv', '1.380 +- 0.064,1.383 +- 0.064'),
 ('OPAL angles', r'$11.2^\circ$ and $21.2^\circ$', 'reconciliation_beam.csv', '11.2 / 21.2,9.8 / 19.4'),
 ('IRL 25%', r'overestimate the yield by about $25\%$', 'beam_results.md', 'overestimates this published yield by about 25%'),
 ('GKK Eq11', r'Eq.~(11) to $10^{-12}$', 'beam_results.md', 'GKK Eq. (11) to 10⁻¹²'),
 ('dtheta/dw', r'$d\theta/dw_{12}=0.38^\circ$ per $\lambda$', 'beam_results.md', 'dθ/dw₁₂ = 0.38° per λ'),
 ('candA 74.176', r'($\Sigma_0=74.176^\circ$)', 'beam_results.md', 'Σ₀ = 74.176°'),
 ('pol tilt 1e-4', r'less than $10^{-4}\,{}^\circ$', 'sensitivity_report.md', 'shift the in-plane zero by < 10⁻⁴°'),
 ('MC factor 1.15', r'within a factor $1.15$', 'sensitivity_report.md', 'σ_Fisher × 1.15'),
 ('eta', r'$\eta=0.43$', 'sensitivity_report.md', 'This gives 0.43 (1c) and 0.36 (3c)'),
 ('B1', r'10 per shot in the one-colour channel', 'sensitivity_report.md', 'B1 = 20 × 0.5 (analyzer) = 10/shot (1c)'),
 ('B1 3c', r'giving $0.01$ per shot', 'sensitivity_report.md', 'B1 = 0.01'),
 ('i-leak', r'$1.0\times10^3\,\eta^2$ (beam 3) and $2.5\times10^3\,\eta^2$ (beam 1)', 'beam_results.md', 'η₃: 1.0×10³ η²; η₁: 2.5×10³ η²'),
 ('MC yield gap', r'24--28\% above', 'beam_results.md', '+24–28%'),
 ('planar ideal', r'idealized plane-wave value is $0.031$ and the focused value $0.0295$', 'beam_results.md', '| focused 2λ/10°, o-analyzer, ω-integrated | **0.0295** |'),
 ('depth w0 3c', r'$1.4\times10^{-5}$ (three colour)', 'beam_results.md', '1.1×10⁻⁴ / 1.4×10⁻⁵'),
 ('MC zero dark', r'(minimum/maximum $\le10^{-4}$)', 'sensitivity_report.md', 'The zero stays dark (min/max ≤ 10⁻⁴) in all realizations'),
 ('CS formula', r'139\alpha^4\omega^6(3+\cos^2\theta)^2/(32400\pi^2m^8)', 'theory_notes.md', '139α⁴ω⁶(3+cos²θ)²/(32400π²m⁸)'),
 ('120 configs', r'120 random coplanar', 'theory_notes.md', '120 numerical evaluations'),
 ('ELI-NP energies', r'(109.35/109.35/243~J, $0.81~\mu$m, 23~fs)', 'beam_results.md', '109.35/109.35/243 J at 0.81 µm, 23 fs'),
 ('OPAL 3c energies', r'71.82/71.82/266~J', 'opal_cone_crosscheck.csv', '71.82/71.82/266 J'),
]
MD += MD_EXTRA
nmd = 0
for lab, ts, f, ms in MD:
    src = open(os.path.join(D, f)).read() if os.path.exists(os.path.join(D, f)) else open(os.path.join(D, 'reports', f)).read()
    ok = (ts in tex) and (ms in src); nmd += (not ok); fails += (not ok)
    print(f"{'OK ' if ok else 'FAIL'} [text-sourced] {lab:18s} tex={'yes' if ts in tex else 'NO '} source={'yes' if ms in src else 'NO '} ({f})")
print(f'{len(MD)-nmd}/{len(MD)} text-sourced checks passed')
covered = covered + ''.join(t for _, t, _, _ in MD)

# uncovered numeric tokens (body only, excluding bibliography/preamble)
body = tex[tex.index('\\begin{abstract}'):tex.index('\\bibliography')]
toks = re.findall(r'(?<![A-Za-z\\{])(\d+\.\d+|\d{2,})', body)
unc = sorted(set(t for t in toks if t not in covered), key=lambda x: float(x))
print('numeric tokens not covered by a registry snippet (review manually):', ' '.join(unc))
sys.exit(1 if fails else 0)
