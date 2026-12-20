import numpy as np, pandas as pd
from dataclasses import replace
from qhp import diagnostics
from qhp.dgp import Calibration
base = Calibration(); out = []
ref = pd.read_csv('results/diagnostics_raw.csv'); rep0, crit0 = diagnostics.report(ref)
for rho in (0.5, 0.8, 0.97):
    cal = replace(base, rho=rho, sigma_eps=base.sd_z * np.sqrt(1 - rho ** 2))
    df = diagnostics.run(120, (0.0, 0.5, 1.0), cal=cal, tag=f"diagnostics_rho{int(rho*100)}")
    r, crit = diagnostics.report(df); r.insert(0, 'rho', rho)
    # rejection rates when the critical values of the calibrated design are used instead
    for k, g in df.groupby('kappa'):
        r.loc[r.kappa == k, 'rej_skew_calib_cv'] = (g.skew_hp < crit0['skew_hp']).mean()
        r.loc[r.kappa == k, 'rej_lrq_calib_cv'] = (g.lr_q > crit0['lr_q']).mean()
    r['cv_skew'] = crit['skew_hp']; r['cv_lr_q'] = crit['lr_q']
    out.append(r)
pd.set_option('display.width', 260)
o = pd.concat(out)
print(o[['rho','kappa','power_skew','power_lr_q','rej_skew_calib_cv','rej_lrq_calib_cv','cv_skew','cv_lr_q','mean_tau_q','rmse HP','rmse qHP80','rmse qHP chosen','rmse eHP chosen']].round(3).to_string(index=False))
o.to_csv('results/diagnostics_by_cycle_length.csv', index=False, float_format='%.4f')
