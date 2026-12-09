"""Fig. 6 of the paper: BER under gamma 0.9 against BER under JPEG quality 30 (a) and
Gaussian blur 5x5 (b) at a worst 64 x 64 block PSNR of 36 dB, per-image targets, mean over
20 test images x 3 keys, 95 % cluster-bootstrap intervals.

Input : ../results/E5_frontier_per_image.csv  (written by revision_experiments.m, block E5)
Output: Fig6_frontier_all_keys.pdf and .png next to this script
Usage : python plot_fig6.py   (Python 3, pandas, matplotlib)
"""
import os
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
r = pd.read_csv(os.path.join(HERE, '..', 'results', 'E5_frontier_per_image.csv'))
r = r[r.TargetWB == 36]


def pt(method, attack):
    z = r[(r.Method == method) & (r.Attack == attack)].iloc[0]
    return z.BER_mean, z.CI95_lo, z.CI95_hi


plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6})
families = [
    ('RDM, causal window (L)', ['RDM L=10', 'RDM L=25', 'RDM L=50', 'RDM L=100'],
     ['L=10', 'L=25', 'L=50', 'L=100'], '#1aa37a', 's', '-'),
    ('LN-QIM (N × N)', ['LN-QIM 5x5', 'LN-QIM 9x9', 'LN-QIM 15x15'],
     ['5×5', '9×9', '15×15'], '#2b7bd6', 'o', '-'),
    ('LN-QIM + floor 0.5 (N × N)', ['LN-QIM 5x5 f=0.5', 'LN-QIM 9x9 f=0.5', 'LN-QIM 15x15 f=0.5'],
     ['5×5', '9×9', '15×15'], '#ee6c2d', 'o', '--')]
singles = [('Plain QIM', 'Plain QIM', '#1b7a1b', 's'), ('LQIM mu=0.346', 'LQIM', '#d43f3a', 'v'),
           ('LQIM mu=10', 'LQIM (μ = 10)', '#e377c2', '^'),
           ('NDM 8x8 blocks', 'NDM 8×8', '#7b4fa0', 'D'), ('NDM 16x16 blocks', 'NDM 16×16', '#9c7cc0', 'D')]
XATK = ['JPEGQ_30', 'GaussianBlur5x5_sigma1_']
YATK = 'Gamma0_9'
common = {'L=10': (5, 2), 'L=25': (5, 2), 'L=50': (-6, 7), '5×5': (6, -5), '9×9': (6, -4), '15×15': (6, -10),
          'f5×5': (-29, -3), 'f9×9': (-29, -2), 'f15×15': (-36, 1), 'LQIM': (6, -3), 'LQIM (μ = 10)': (5, 4),
          'NDM 8×8': (-12, 8), 'NDM 16×16': (-22, -13)}
offsets = {0: dict(common, **{'L=100': (-30, 6), 'Plain QIM': (5, -10)}),
           1: dict(common, **{'L=100': (-14, -12), 'Plain QIM': (-8, -12)})}

fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1))
for k, ax in enumerate(axs):
    for name, methods, labels, col, mk, ls in families:
        xs, ys = [], []
        for m, lab in zip(methods, labels):
            x, xl, xh = pt(m, XATK[k])
            y, yl, yh = pt(m, YATK)
            ax.errorbar(x, y, xerr=[[x - xl], [xh - x]], yerr=[[y - max(yl, 0.05)], [yh - y]], fmt='none',
                        ecolor=col, elinewidth=0.5, alpha=0.4, capsize=1.5)
            xs.append(x); ys.append(y)
            key = ('f' + lab) if 'floor' in name else lab
            ax.annotate(lab, (x, y), xytext=offsets[k].get(key, (4, 3)), textcoords='offset points',
                        color=col, fontsize=7)
        ax.plot(xs, ys, ls, color=col, marker=mk, ms=4.5, lw=1.2, label=name)
    for m, lab, col, mk in singles:
        x, xl, xh = pt(m, XATK[k])
        y, yl, yh = pt(m, YATK)
        ax.errorbar(x, y, xerr=[[x - max(xl, 0.012)], [xh - x]], yerr=[[y - max(yl, 0.05)], [yh - y]], fmt=mk,
                    color=col, mec='k', mew=0.4, ms=5, elinewidth=0.5, capsize=1.5)
        ax.annotate(lab, (x, y), xytext=offsets[k].get(lab, (4, 3)), textcoords='offset points',
                    color=col, fontsize=7)
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim((0.04, 40) if k == 0 else (0.8, 40)); ax.set_ylim(0.1, 120)
    ax.grid(True, which='major', lw=0.4, color='0.85'); ax.grid(True, which='minor', lw=0.3, ls=':', color='0.88')
    ax.set_xlabel('BER under JPEG Q=30 (%)' if k == 0 else 'BER under Gaussian blur 5×5 (%)')
    ax.set_ylabel('BER under gamma 0.9 (%)'); ax.set_title('(a)' if k == 0 else '(b)', fontsize=8)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h[:3], l[:3], loc='lower center', ncol=3, frameon=False, fontsize=7, bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.07, 1, 1))
fig.savefig(os.path.join(HERE, 'Fig6_frontier_all_keys.pdf'))
fig.savefig(os.path.join(HERE, 'Fig6_frontier_all_keys.png'), dpi=300)
