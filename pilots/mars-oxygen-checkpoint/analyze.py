"""Conditional source/sink and co-product sensitivities from published summaries."""
import csv, math, json
from pathlib import Path
from statistics import NormalDist
import numpy as np
P = Path(__file__).resolve().parent
d = json.loads((P/'inputs.json').read_text())
c=d["constants"]; normal=NormalDist(); z=normal.inv_cdf(.95)
def save(name,rows):
    with (P/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        for r in rows: w.writerow({k:format(v,'.12g') if isinstance(v,float) else v for k,v in r.items()})
rise=d["end_O2_ppmv_approx"]-d["end_predicted_O2_if_constant_Ar_ratio_ppmv_approx"]
rise_log=math.log(d["end_O2_ppmv_approx"]/d["end_predicted_O2_if_constant_Ar_ratio_ppmv_approx"])
fall_days=d["fall_elapsed_days_approx"]; fall=d["fall_O2_Ar_fraction_approx"]
sol=c["sol_seconds"]; elapsed=np.diff(d["rise_sols"])[0]*sol
M=sum(d["annual_mole_fractions"][k]*d["molar_masses_g_mol"][k] for k in d["annual_mole_fractions"])/sum(d["annual_mole_fractions"].values())/1000
p=d["end_pressure_mbar"]*100; g=c["gravity_m_s2"]; H=c["gas_constant"]*c["reference_temperature_K"]/(M*g)
rows=[]
for h in [100,500,1000,5000,10000,math.inf]:
    f=-math.expm1(-h/H) if math.isfinite(h) else 1.
    excess_mol=rise*1e-6*p/(g*M)*f
    mass=excess_mol*d["molar_masses_g_mol"]["O2"]/1000
    rate=mass/elapsed
    work=excess_mol*c["CO2_split_standard_G_J_per_mol_O2"]/elapsed
    moxie=rate*1000*3600/c["MOXIE_design_flow_g_hour"]*c["MOXIE_design_power_W"]
    rows.append(dict(height_m=h,column_fraction=f,oxygen_excess_mol_m2=excess_mol,oxygen_excess_kg_m2=mass,net_kg_m2_s=rate,CO_vented_ppmv_if_fully_retained=2*rise,standard_state_chemical_W_m2=work,MOXIE_design_scaling_W_m2=moxie,collector_area_ratio_at_assumed_100W_m2=moxie/100))
save("column-budget.csv",rows)
# Check molar hydrostatic integral vs ideal-gas bottom density times isothermal scale height.
assert math.isclose(p/(g*M),p/(c["gas_constant"]*c["reference_temperature_K"])*H,rel_tol=1e-12)
loss=[]
for label,f,t in [("MY33",fall,fall_days),("MY31",d["MY31_fall_fraction_approx"],d["MY31_fall_sols_approx"]*sol/86400)]:
    for life in [1,10,20]:
        no_source=math.exp(-t/(365.25*life))
        loss.append(dict(event=label,elapsed_days=t,observed_tracer_normalized_ratio=f,assumed_minimum_lifetime_earth_years=life,minimum_ratio_if_nonnegative_source=no_source,extra_decrease_fraction_of_start=no_source-f,extra_decrease_fraction_of_no_source=(no_source-f)/no_source,observed_effective_lifetime_days=-t/math.log(f),additional_first_order_loss_per_day=max(0.,-math.log(f)/t-1/(365.25*life))))
save("loss-budget.csv",loss)
# Sensitivity: approximate typical relative errors interpreted as log-standard errors.
# One-sided test of decline beyond slow-loss-only boundary. Worst-case null is zero generation.
rng=np.random.default_rng(231222)
trials=[]
null_mu=-fall_days/(365.25*d["photochemical_lifetime_lower_earth_years"])
alt_mu=math.log(fall)
for s in [.05,.10,.18]:
    for rho in [0.,.5,.9]:
        sd=math.sqrt(2*(1-rho)*(s*s+d["Ar_typical_fractional_error"]**2))
        threshold=null_mu-z*sd
        for bias in [0.,-.05,.05]:
            null=rng.normal(null_mu+bias,sd,200000)
            alt=rng.normal(alt_mu+bias,sd,200000)
            trials.append(dict(O2_assumed_log_sigma=s,Ar_assumed_log_sigma=d["Ar_typical_fractional_error"],same_species_temporal_error_correlation=rho,assumed_differential_log_bias=bias,delta_log_sigma=sd,decision_threshold=threshold,analytical_false_flag=normal.cdf((threshold-null_mu-bias)/sd),sim_false_flag=np.mean(null<threshold).item(),analytical_power=normal.cdf((threshold-alt_mu-bias)/sd),sim_power=np.mean(alt<threshold).item()))
save("loss-sensitivity.csv",trials)
co=[]
for retention in [0,.1,.25,.5,1.]:
    signal=2*rise*retention
    for sd in [50.,100.,200.]:
        threshold=z*sd
        sim=np.mean(rng.normal(signal,sd,200000)>threshold).item()
        co.append(dict(retained_fraction=retention,expected_excess_ppmv=signal,assumed_CO_Ar_referenced_difference_sigma_ppmv=sd,nominal_false_flag=.05,sim_false_flag=np.mean(rng.normal(0,sd,200000)>threshold).item(),analytic_power=1-normal.cdf((threshold-signal)/sd),sim_power=sim))
save("coproduct-sensitivity.csv",co)
print("rise ppm",rise,"ratio log change",rise_log,"sols",elapsed/sol,"H",H)
print("full column",rows[-1])
print("required sigma log difference for 90% power", (null_mu-alt_mu)/(z+normal.inv_cdf(.90)))
print("required CO difference sigma ppm for 90% power at retention 1 / .1",2*rise/(z+normal.inv_cdf(.90)),.2*rise/(z+normal.inv_cdf(.90)))
