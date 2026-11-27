"""
Generate 4 publication-quality figures in results/figures/ from Phase A & Phase B JSON outputs.
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    'font.size': 10,
    'axes.titlesize': 11,
    'axes.labelsize': 10,
    'legend.fontsize': 8.5,
    'figure.dpi': 180,
    'axes.grid': True,
    'grid.alpha': 0.25,
})


def fig1_desi_bao_pulls(d1):
    os.makedirs('results/figures', exist_ok=True)
    part_a = d1['part_a_anisotropic_13pt_fullcov']
    pulls_hd = part_a['TS_fixed_0737']['H_dressed']['pulls']
    pulls_hb_l = part_a['TS_fixed_0737']['H_bare_lapse_13']['pulls']
    pulls_mp = part_a['TS_free']['H_bare_morphon_perc']['pulls']

    labels = [f"z={p['z']:.3f}\n{p['qty'].replace('_over_rs','')}" for p in pulls_hd]
    x = np.arange(len(labels))

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 6.8), sharex=True, gridspec_kw={'height_ratios': [1.0, 1.3]})

    # Top panel: pred / obs ratio
    r_hd = [p['pred'] / p['obs'] for p in pulls_hd]
    r_hbl = [p['pred'] / p['obs'] for p in pulls_hb_l]
    r_mp = [p['pred'] / p['obs'] for p in pulls_mp]
    r_err = [p['err'] / p['obs'] for p in pulls_hd]

    ax1.axhline(1.0, color='k', lw=1.0, ls='--')
    ax1.fill_between(x, 1 - np.array(r_err), 1 + np.array(r_err), color='gray', alpha=0.2, label='DESI DR2 $1\\sigma$ band')
    ax1.plot(x, r_hd, 's--', color='#d62728', ms=5, label=r'TS $H_{\mathrm{dressed}}$ ($f_{v0}=0.737$, $\chi^2=95.38$)')
    ax1.plot(x, r_hbl, 'o-', color='#1f77b4', ms=5.5, label=r'TS $H_{\mathrm{bare}}\,\bar{\gamma}^{1/3}$ ($f_{v0}=0.737$, $\chi^2=34.01$)')
    ax1.plot(x, r_mp, 'D-', color='#2ca02c', ms=5, label=r'TS Morphon Percolation ($\eta_{\mathcal{Q}}=+0.050$, $\chi^2=13.22$)')
    ax1.set_ylabel(r'Model / DESI DR2 Ratio')
    ax1.set_title('DESI DR2 13-Point Anisotropic BAO Comparison (Full Covariance)')
    ax1.legend(loc='lower left', ncol=2)

    # Bottom panel: signed sigma pulls
    w = 0.26
    ax2.axhline(0.0, color='k', lw=0.9)
    ax2.axhspan(-2.0, 2.0, color='green', alpha=0.07)
    ax2.bar(x - w, [p['pull_sigma'] for p in pulls_hd], width=w, color='#d62728', alpha=0.85, label=r'$H_{\mathrm{dressed}}$')
    ax2.bar(x,     [p['pull_sigma'] for p in pulls_hb_l], width=w, color='#1f77b4', alpha=0.85, label=r'$H_{\mathrm{bare}}\,\bar{\gamma}^{1/3}$')
    ax2.bar(x + w, [p['pull_sigma'] for p in pulls_mp], width=w, color='#2ca02c', alpha=0.85, label=r'Morphon Percolation')
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8, rotation=25, ha='right')
    ax2.set_ylabel(r'Pull $(\mathrm{Model}-\mathrm{Obs})/\sigma$')
    ax2.legend(loc='lower left', ncol=3)

    plt.tight_layout()
    plt.savefig('results/figures/fig1_desi_dr2_bao_pulls.png')
    plt.close(fig)


def fig2_pantheon_sweep(d2):
    sweep = d2['sweep']
    pv = d2['pv_check']

    z_m = [r['z_min'] for r in sweep]
    lnB = [r['lnB'] for r in sweep]
    fv_med = [r['TS']['Q'][0] for r in sweep]
    fv_hi = [r['TS']['Q'][0] + r['TS']['Q'][1] for r in sweep]
    fv_lo = [r['TS']['Q'][0] - r['TS']['Q'][2] for r in sweep]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.8, 6.2), sharex=True)

    ax1.axhline(0.0, color='k', lw=0.9, ls='--')
    ax1.axhline(1.0, color='gray', lw=0.8, ls=':')
    ax1.axhline(5.0, color='gray', lw=0.8, ls=':')
    ax1.axvline(0.054, color='#ff7f0e', lw=1.2, ls='-.', label=r'Homogeneity scale $\mathrm{SHS}_\alpha = 0.054$')
    ax1.plot(z_m, lnB, 'o-', color='#1f77b4', ms=4.5, label=r'P+1690 (Dirac-delta SALT2)')
    ax1.plot([r['z_min'] for r in pv], [r['lnB'] for r in pv], 's--', color='#d62728', ms=6, label=r'PV check ($\sigma_v = 250\ \mathrm{km\,s^{-1}}$)')
    ax1.set_ylabel(r'$\ln B = \ln(Z_{\mathrm{TS}} / Z_{\Lambda\mathrm{CDM}})$')
    ax1.set_title(r'Pantheon+ P+1690 $z_{\min}$ Sweep & 4-Way $f_{v0}$ Convergence')
    ax1.legend(loc='upper right')

    ax2.plot(z_m, fv_med, 'o-', color='#1f77b4', ms=4.5, label=r'P+1690 $f_{v0}$ median $\pm 1\sigma$')
    ax2.fill_between(z_m, fv_lo, fv_hi, color='#1f77b4', alpha=0.2)
    ax2.axhline(0.737, color='#2ca02c', lw=1.3, ls='--', label=r'Fiducial $f_{v0} = 0.737$ (P+1690 $z_{\min}=0.055$)')
    ax2.axhline(0.7367, color='#9467bd', lw=1.1, ls=':', label=r'DESI DR2 13-pt BAO ($f_{v0}=0.7367$)')
    ax2.axhline(0.736, color='#8c564b', lw=1.0, ls='-.', label=r'Strong Lensing ($f_{v0}=0.736$)')
    ax2.set_xlabel(r'Minimum CMB-frame redshift cut $z_{\min}$')
    ax2.set_ylabel(r'Void volume fraction $f_{v0}$')
    ax2.set_ylim(0.66, 0.80)
    ax2.legend(loc='upper right', ncol=2)

    plt.tight_layout()
    plt.savefig('results/figures/fig2_pantheon_zmin_sweep.png')
    plt.close(fig)


def fig3_joint_evidence(d3):
    models = ['Flat_LCDM', 'Curved_LCDM', 'w0waCDM', 'TS_morphon_dnw', 'TS_morphon_perc', 'TS_H_bare_lapse_13', 'TS_H_dressed']
    labels = [r'Flat $\Lambda$CDM', r'Curved $\Lambda$CDM', r'$w_0 w_a$CDM', r'TS Morphon+DNW', r'TS Morphon Perc.', r'TS $H_{\mathrm{bare}}\,\bar{\gamma}^{1/3}$', r'TS $H_{\mathrm{dressed}}$']

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.6))
    x = np.arange(len(models))
    w = 0.36

    for ax, metric, title in [(ax1, 'logZ', r'$\Delta \ln Z$ vs. Flat $\Lambda$CDM (Higher is Better)'),
                              (ax2, 'BIC', r'$\Delta \mathrm{BIC}$ vs. Flat $\Lambda$CDM (Lower is Better)')]:
        v55 = [d3['zmin_0.055'][m][metric] - d3['zmin_0.055']['Flat_LCDM'][metric] for m in models]
        v75 = [d3['zmin_0.075'][m][metric] - d3['zmin_0.075']['Flat_LCDM'][metric] for m in models]
        ax.axhline(0.0, color='k', lw=0.9)
        ax.bar(x - w / 2, v55, width=w, color='#1f77b4', alpha=0.85, label=r'$z_{\min}=0.055$')
        ax.bar(x + w / 2, v75, width=w, color='#ff7f0e', alpha=0.85, label=r'$z_{\min}=0.075$')
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=28, ha='right', fontsize=8.5)
        ax.set_title(title)
        ax.legend(loc='best')
        if metric == 'logZ':
            ax.set_ylim(-25, 16)
            for idx_b, val in enumerate(v55):
                if val < -25:
                    ax.text(idx_b - w / 2, -23.5, f'{val:.0f}', ha='center', va='bottom', fontsize=7.5, color='#1f77b4', fontweight='bold')
            for idx_b, val in enumerate(v75):
                if val < -25:
                    ax.text(idx_b + w / 2, -19.5, f'{val:.0f}', ha='center', va='bottom', fontsize=7.5, color='#ff7f0e', fontweight='bold')
        else:
            ax.set_ylim(-25, 45)
            for idx_b, val in enumerate(v55):
                if val > 45:
                    ax.text(idx_b - w / 2, 42, f'+{val:.0f}', ha='center', va='top', fontsize=7.5, color='#1f77b4', fontweight='bold')
            for idx_b, val in enumerate(v75):
                if val > 45:
                    ax.text(idx_b + w / 2, 34, f'+{val:.0f}', ha='center', va='top', fontsize=7.5, color='#ff7f0e', fontweight='bold')

    fig.suptitle(r'Joint Pantheon+ (P+1690) + DESI DR2 + Planck $\theta_*$ Evidence Comparison', y=1.01)
    plt.tight_layout()
    plt.savefig('results/figures/fig3_joint_evidence_comparison.png', bbox_inches='tight')
    plt.close(fig)


def fig4_lapse_and_growth(d4, d5):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.8, 4.4))

    # Left: 2MRS quartiles
    qs = d4['quartiles']
    q_x = np.arange(1, 5)
    q_y = [q['mean_dmu'] for q in qs]
    q_e = [q['err_floor'] for q in qs]
    q_lbl = [f"Q{q['quartile']}\n<δ>={q['mean_delta']:+.2f}" for q in qs]

    ax1.axhline(0.0, color='k', lw=0.9, ls='--')
    ax1.errorbar(q_x, q_y, yerr=q_e, fmt='o-', color='#1f77b4', capsize=4, lw=1.5, label=r'2MRS $\delta_{10\,\mathrm{Mpc}}$ binned $\langle\Delta\mu\rangle$ ($\sigma_{\mathrm{int}}=0.199$)')
    ax1.set_xticks(q_x)
    ax1.set_xticklabels(q_lbl, fontsize=8.5)
    ax1.set_ylabel(r'Mean Hubble Residual $\langle\Delta\mu\rangle$ (mag)')
    ax1.set_title(r'2MRS Regional Lapse Quartiles & Full-Cov GLS ($N=610/626$)')
    if 'gls_full_covariance' in d4:
        gls = d4['gls_full_covariance']
        v_str = f"Full-Cov GLS Void-vs-Wall: {gls['void_vs_wall_split']['coef']:+.4f}±{gls['void_vs_wall_split']['err']:.4f} mag ({gls['void_vs_wall_split']['snr']:+.2f}σ)"
        ax1.text(0.03, 0.05, v_str, transform=ax1.transAxes, fontsize=8.0, bbox=dict(boxstyle='round', facecolor='#eef6ff', alpha=0.85))
    ax1.legend(loc='upper right')

    # Right: Phase B f*sigma8(z)
    ga = d5['growth_audit']
    z_g = ga['z_grid']
    if 'fs8_D' in ga:
        ax2.plot(z_g, ga['fs8_D'], '-', color='#1f77b4', lw=2.2, label=rf"Lapse-Wall ODE+Kaiser ($S_8={ga['mode_D_lapse_wall_ODE']['S8']:.3f}, \chi^2={ga['mode_D_lapse_wall_ODE']['chi2_rsd']:.1f}$)")
    ax2.plot(z_g, ga['fs8_A'], ':', color='#2ca02c', lw=1.7, label=r'Wall-Frame EdS ($S_8=0.789$)')
    ax2.plot(z_g, ga['fs8_C'], '-.', color='#ff7f0e', lw=1.5, label=r'Coupled $\mathcal{Q}_{\mathcal{D}}$ ODE ($S_8=0.703$)')
    ax2.plot(z_g, ga['fs8_B'], '--', color='#d62728', lw=1.5, label=r'Bare Volume ODE ($S_8=0.489$)')
    rsd = np.array(ga['rsd_data'])
    ax2.errorbar(rsd[:, 0], rsd[:, 1], yerr=rsd[:, 2], fmt='ko', ms=4.5, capsize=3, label='SDSS/BOSS/eBOSS RSD')
    ax2.set_xlabel(r'Redshift $z$')
    ax2.set_ylabel(r'$f\sigma_8(z)$')
    ax2.set_title(r'Phase B Structure Growth Audit (Test 10 / arXiv:2511.17160)')
    ax2.set_xlim(0.0, 1.55)
    ax2.set_ylim(0.0, 0.72)
    ax2.legend(loc='lower right')

    plt.tight_layout()
    plt.savefig('results/figures/fig4_2mrs_lapse_and_growth.png')
    plt.close(fig)


def main():
    with open('results/task1_desi_dr2.json') as f: d1 = json.load(f)
    with open('results/task2_pantheon_sweep.json') as f: d2 = json.load(f)
    with open('results/task3_joint_sampler.json') as f: d3 = json.load(f)
    with open('results/task4_environmental_lapse.json') as f: d4 = json.load(f)
    with open('results/task5_phase_b_growth_buchert.json') as f: d5 = json.load(f)

    fig1_desi_bao_pulls(d1)
    fig2_pantheon_sweep(d2)
    fig3_joint_evidence(d3)
    fig4_lapse_and_growth(d4, d5)
    print("Generated 4 figures in results/figures/.")


if __name__ == '__main__':
    main()
