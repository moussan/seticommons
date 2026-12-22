"""Velocity-directed photon recoil, independent DNS timing-summary check.
Python 3.12.16, NumPy 2.3.5. No network, no raw TOAs or reserved targets.
"""
from pathlib import Path
import csv, math, json, sys, itertools
import numpy as np
from statistics import NormalDist

H=Path(__file__).resolve().parent
O=Path(sys.argv[1]) if len(sys.argv)>1 else H
D=json.loads((H/'inputs.json').read_text())
G=6.67430e-11
c=299792458.
GM=1.3271244e20
MS=GM/G
Tsol=GM/c**3
P=86400*D['P_orb_d']
e=D['eccentricity']
mp,mc=D['m_p_solar'],D['m_c_solar']
Pspin=D['P_spin_s']
Pobs=D['P_orb_dot_obs']
sig=D['P_orb_dot_formal_sigma']
nd=NormalDist()
z=nd.inv_cdf(.95)
z90=nd.inv_cdf(.90)
F0=.005
# Source Table 2 gives rounded component masses. Retain their ratio while
# normalizing to the separately printed higher precision total mass.
M= D['total_mass_solar']
mp,mc=mp*M/(mp+mc),mc*M/(mp+mc)

def write(name, rows):
    O.mkdir(parents=True,exist_ok=True)
    with (O/name).open('w',encoding='utf-8',newline='') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)

def props(a,b,ecc=e,I=1e38,C=0.):
    m=a+b; mr=a*b/m*MS
    V=(2*math.pi*GM*m/P)**(1/3)
    Va=V*b/m
    E=.5*mr*V*V
    enh=(1+73/24*ecc**2+37/96*ecc**4)/(1-ecc**2)**3.5
    PGR=192*math.pi/5*(2*math.pi*Tsol/P)**(5/3)*a*b*m**(-1/3)*enh
    # Both period derivatives have the same fractional external Doppler drift C/P.
    spin_int=D['P_spin_dot_obs']-C*Pspin/P
    L=4*math.pi**2*I*spin_int/Pspin**3
    J=2*P*L/(m*MS*c*c) # isotropic spin mass loss; adds a positive period derivative
    bcoef=3*P*L*Va/(2*E*c)
    K=bcoef/PGR
    return dict(V=V,Va=Va,E=E,eccentric_enhancement=enh,PGRmag=PGR,spin_int=spin_int,
                L=L,J=J,bcoef=bcoef,K=K,model_pdot_shift=-F0*bcoef,
                work_W=F0*L*Va/c,beam_rms_W=F0*L,peak_fraction=F0*math.sqrt((1+ecc)/(1-ecc)),
                f_max=math.sqrt((1-ecc)/(1+ecc)))

base=props(mp,mc)
PGR=base['PGRmag']
K=base['K']
signal=F0*base['bcoef']
# Independent luminosity conversion from printed frequency rather than period.
Lfreq=-4*math.pi**2*1e38*D['nu_spin_hz']*D['nu_spin_dot_obs']
assert math.isclose(Lfreq,base['L'],rel_tol=1e-5)
# Exact same coefficient derived from acceleration g and the velocity scaling.
assert math.isclose(base['bcoef'],3*P*base['L']/(mp*MS*c*base['V']),rel_tol=1e-14)
# With external correction C, positive decay residual is (-Pobs+C+J-PGR)/PGR.
# C=0 uses observed spin derivative only as nominal budget. It is not a
# physically corrected measurement or claimed significant anomaly.
y_at0=(-Pobs+base['J']-PGR)/PGR
# Solve the conditional C needed for zero residual or for the fixed brake,
# including tiny spin derivative dependence of L(C), without interpreting any
# such correction as a measured distance.
def correction_needed(frac):
    # Pobs=-PGR+C+J(C)-frac*bcoef(C); J and bcoef linear in C
    coefficient_at0 = base['J'] - frac*base['bcoef']
    dLratio_dC=-Pspin/(P*D['P_spin_dot_obs'])
    C=(Pobs+PGR-coefficient_at0)/(1.+coefficient_at0*dLratio_dC)
    q=props(mp,mc,C=C)
    assert math.isclose(Pobs, -q['PGRmag']+C+q['J']-frac*q['bcoef'],abs_tol=1e-25)
    return C

Czero=correction_needed(0.)
Cf=correction_needed(F0)
q=props(mp,mc,C=Czero)
# This is a sensitivity reference using zero-residual calibration, not an
# attempted constraint or independent correction.
optimistic_limit=z*sig/q['bcoef']
sig90=signal/(z+z90)
def fmt(v): return f'{v:.12g}'
metrics={
    'orbital_period_s':P,'eccentricity':e,'rms_speed_pulsar_m_s':base['Va'],
    'binding_energy_J':base['E'],'eccentric_GW_enhancement':base['eccentric_enhancement'],
    'leading_GR_decay_magnitude':PGR,'spin_down_power_W_I_1e38':base['L'],
    'spin_power_frequency_check_relative_difference':Lfreq/base['L']-1,
    'ordinary_spin_mass_loss_Pdot':base['J'],'ordinary_spin_mass_loss_ppm':base['J']/PGR*1e6,
    'GR_gain_per_unit_f':K,'benchmark_added_decay_ppm':F0*K*1e6,
    'benchmark_delta_Pdot':-signal,'benchmark_beam_rms_W':base['beam_rms_W'],
    'benchmark_orbital_work_W':base['work_W'],'benchmark_peak_fraction':base['peak_fraction'],
    'max_physical_f_for_fixed_power_budget':base['f_max'],
    'uncorrected_residual_ppm_including_nominal_mass_loss':y_at0*1e6,
    'reported_measurement_sigma_ppm':sig/PGR*1e6,
    'C_needed_if_zero_recoil':Czero,'C_needed_if_benchmark':Cf,
    'C_difference_benchmark_minus_zero':Cf-Czero,
    'spin_dot_fractional_correction_at_Czero':q['spin_int']/D['P_spin_dot_obs']-1,
    'hypothetical_upper_f_at_zero_residual_formal_error_only':optimistic_limit,
    'required_sigma_for_90pct_power_Pdot':sig90,
    'required_sigma_for_90pct_power_ppm':sig90/PGR*1e6,
    'formal_precision_improvement_factor':sig/sig90,
    'uncorrected_residual_note':'NOT an intrinsic residual: no measured C'
}
write('comparison-budget.csv',[{'quantity':k,'value':fmt(v) if isinstance(v,float) else v} for k,v in metrics.items()])

# Fixed C scenarios: these are not a distance-model grid or confidence set.
# Czero and Cf are algebraic reference corrections, not measured values.
scenarios=[]
for name,C in [('illustrative_minus_2e-14',-2e-14),('illustrative_minus_1e-14',-1e-14),
               ('zero_residual_required_C',Czero),('benchmark_required_C',Cf),
               ('illustrative_minus_5e-15',-5e-15),('omit_kinematic_correction',0.),
               ('illustrative_plus_1e-14',1e-14)]:
    cc=props(mp,mc,C=C)
    excess=(-Pobs+C+cc['J']-cc['PGRmag'])/cc['PGRmag']
    lo=excess-z*sig/cc['PGRmag']
    up=excess+z*sig/cc['PGRmag']
    # Use formal Pdot uncertainty with other parameters held fixed only.
    scenarios.append({'scenario_not_measured':name,'C_orbital_pdot':fmt(C),
                      'signed_excess_ppm':fmt(excess*1e6),'upper_f_if_C_known_exactly':fmt(up/cc['K']),
                      'lower_f_if_C_known_exactly':fmt(lo/cc['K']),
                      'excludes_benchmark_if_C_known_exactly':int(up/cc['K']<F0)})
write('conditional-correction.csv',scenarios)

# Shklovskii term from Eq. 13. Illustrative distances spanning the article's
# discussed broad range, never chosen by imposing GR. Without independent
# distance or a Galactic model posterior, no corrected residual is identified.
mu2=D['mu_ra_mas_yr']**2+D['mu_dec_mas_yr']**2
mas=math.pi/(180*3600*1000); yr=365.25*86400; kpc=3.085677581491367e19
direct=P*kpc*(mas/yr)**2*mu2/c
approx=2.10e-16*D['P_orb_d']*mu2
assert math.isclose(direct,approx,rel_tol=.003)
dist=[]
for d in (4,6,8,10,12,14,16,18,20):
    shk=direct*d
    diff_mu=2*math.sqrt((D['mu_ra_mas_yr']*D['mu_ra_sigma_mas_yr'])**2+(D['mu_dec_mas_yr']*D['mu_dec_sigma_mas_yr'])**2)
    # Illustrative independent proper-motion errors only; covariance unknown.
    shk_sigma=shk*diff_mu/mu2
    dist.append({'assumed_distance_kpc':d,'Shklovskii_Pdot':fmt(shk),
                 'pm_independent_sigma_Pdot':fmt(shk_sigma),
                 'Galactic_Pdot_required_for_zero':fmt(Czero-shk),
                 'Galactic_Pdot_required_for_benchmark':fmt(Cf-shk),
                 'distance_change_equivalent_at_fixed_Galactic_term_kpc':fmt((Cf-Czero)/direct)})
write('distance-diagnostics.csv',dist)

# Sensitivity envelope, not a combined probability model. Use the paper's
# two LT-corrected system masses with the central mass ratio, and the rectangular
# component-mass/eccentricity shifts to keep unknown correlations explicit.
sens=[]
for lab,m in [('DDGR_total',M),('LT2',D['total_mass_LT2_solar']),('LT4',D['total_mass_LT4_solar'])]:
    for I in (.8e38,1e38,1.39e38,2e38):
        a,b=m*mp/M,m*mc/M
        x=props(a,b,I=I)
        sens.append({'mass_model':lab,'I_kg_m2':fmt(I),'GR_magnitude':fmt(x['PGRmag']),
                     'difference_GR_ppm':fmt(1e6*(x['PGRmag']/PGR-1)),
                     'benchmark_ppm':fmt(1e6*F0*x['K']),
                     'hypothetical_zero_residual_upper_f_formal_only':fmt(z*sig/x['bcoef'])})
for sa,sb,se in itertools.product((-1,1),repeat=3):
    x=props(mp+sa*D['mass_rounded_sigma_solar'],mc+sb*D['mass_rounded_sigma_solar'],
            e+se*D['eccentricity_sigma'])
    sens.append({'mass_model':f'formal_box_{sa}_{sb}_{se}','I_kg_m2':fmt(1e38),
                 'GR_magnitude':fmt(x['PGRmag']),'difference_GR_ppm':fmt(1e6*(x['PGRmag']/PGR-1)),
                 'benchmark_ppm':fmt(1e6*F0*x['K']),
                 'hypothetical_zero_residual_upper_f_formal_only':fmt(z*sig/x['bcoef'])})
write('model-sensitivity.csv',sens)

# Independently integrate the velocity law using uniform mean anomaly.
def v_of_phase(ph,e):
    m=np.mod(ph,2*np.pi)
    E=m.copy()
    for i in range(16): E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    assert np.max(np.abs(E-e*np.sin(E)-m))<3e-14
    return np.stack((-np.sin(E)/(1-e*np.cos(E)),np.sqrt(1-e**2)*np.cos(E)/(1-e*np.cos(E))),axis=1)
ors=[]
for N in (8192,65536):
    phase=2*np.pi*np.arange(N)/N
    vv=v_of_phase(phase,e)
    mm=np.mean(vv,axis=0)
    vv2=np.mean(np.sum(vv**2,axis=1))
    assert np.max(np.abs(mm))<1e-12 and abs(vv2-1.)<1e-12
    for frac in (0.,1/8,1/4,1/2):
        vd=v_of_phase(phase-2*np.pi*frac,e)
        wr=np.mean(np.sum(vv*vd,axis=1))
        ors.append({'samples':N,'delay_fraction':frac,'delay_s':fmt(P*frac),
                    'mean_normalized_momentum':fmt(float(np.linalg.norm(np.mean(vd,axis=0)))),
                    'work_ratio':fmt(float(wr)),'benchmark_added_decay_ppm':fmt(float(F0*K*1e6*wr))})
for i in range(4): assert abs(float(ors[i]['work_ratio'])-float(ors[i+4]['work_ratio']))<1e-10
write('orbit-integral.csv',ors)

# Conditional tests at formal measurement-only sigma and scaled uncertainties.
# Reuse same standard normal noise for the true brake and equal-work natural drag.
rng=np.random.default_rng(20261222); N=250000; noise=rng.standard_normal(N)
sim=[]
for s_label,s_assumed in [('formal_only',sig),('twice_formal',2*sig),('ten_times_formal',10*sig),
                         ('90pct_target_precision',sig90)]:
    for label,amp in [('zero',0.),('fixed_brake',signal),('equal_work_natural_drag',signal)]:
        v=amp+s_assumed*noise
        flag=int(np.count_nonzero(v>z*s_assumed))
        reject=int(np.count_nonzero(v<signal-z*s_assumed))
        analytic=1-nd.cdf(z-amp/s_assumed)
        a_reject=nd.cdf((signal-amp)/s_assumed-z)
        assert abs(flag/N-analytic)<.006 and abs(reject/N-a_reject)<.006
        sim.append({'uncertainty_scenario':s_label,'sigma_Pdot':fmt(s_assumed),'truth':label,'trials':N,
                    'extra_decay_flags':flag,'flag_percent':fmt(100*flag/N),
                    'analytic_flag_percent':fmt(100*analytic),'benchmark_excluded':reject,
                    'exclude_percent':fmt(100*reject/N),'analytic_exclude_percent':fmt(100*a_reject)})
write('conditional-trials.csv',sim)
print(json.dumps(metrics,indent=2))
print('Recoil identity, independent spin-frequency power, Shklovskii conversion, quadrature convergence and Gaussian probability checks passed.')
