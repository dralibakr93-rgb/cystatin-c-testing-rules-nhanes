"""Main Figures 1-4 and eFigure 2 (navy with greys, panel letters, numbers printed beside forest rows,
grey heat maps). Reads saved result CSVs only. Run after supplement_figures.py: this script replaces the four
main figures and eFigure 2 written there, and leaves eFigures 1 and 3 unchanged.
Usage: python3 code/figures/main_figures.py <results dir> <figure dir>"""
import sys, os, logging, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

RES, FIG = sys.argv[1], sys.argv[2]
logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)
INK, SEC, REF, BAND = '#1A1A1A', '#6E6E68', '#7C7A75', '#EDEDEB'
NAVY, GREY = '#1F3A5F', '#7C7A75'
MM = 1 / 25.4
plt.rcParams.update({'font.family': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 8, 'axes.labelsize': 8,
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
    'xtick.major.size': 2.4, 'ytick.major.size': 2.4, 'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.spines.top': False, 'axes.spines.right': False, 'text.color': INK, 'axes.labelcolor': INK,
    'xtick.color': INK, 'ytick.color': INK, 'axes.edgecolor': INK, 'pdf.fonttype': 42, 'ps.fonttype': 42,
    'svg.fonttype': 'none', 'axes.unicode_minus': False, 'legend.frameon': False})
S1, S3 = 'NHANES 1999-2002', 'NHANES III 1988-1994'
SV = [(S1, NAVY, 's', NAVY, 'NHANES 1999-2002 (main survey)'), (S3, GREY, 'o', 'white', 'NHANES III 1988-1994 (second survey)')]
RULES = ['NICE', 'Shlipak', 'Lees', 'Peralta', 'Union', 'Everyone']
NAME = {'NICE': 'KDIGO 2012 / NICE', 'Shlipak': 'Shlipak 2013', 'Lees': 'Lees and Shlipak 2022', 'Peralta': 'Peralta 2015 score',
        'Union': 'Combined window', 'Everyone': 'Test everyone'}
DEF = {'NICE': 'eGFRcr 45-59, UACR <30', 'Shlipak': 'eGFRcr 60-74, UACR <30', 'Lees': 'Age >65, eGFRcr 45-74',
       'Peralta': 'Age ≥45, eGFRcr >60, ≥17 points', 'Union': 'eGFRcr 45-74, UACR <30', 'Everyone': 'All adults'}

def letter(ax, s, x=0.0, y=1.0, fig=None):
    (fig or ax.figure).text(x, y, s, fontsize=10, fontweight='bold', ha='left', va='top')

def collisions(fig):
    fig.canvas.draw(); r = fig.canvas.get_renderer(); boxes = []
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text().strip() and t.get_rotation() in (0, 0.0, 90, 90.0):
            boxes.append((t.get_text()[:30], t.get_window_extent(r)))
    hits = []
    for i in range(len(boxes)):
        for j in range(i + 1, len(boxes)):
            a, b = boxes[i][1], boxes[j][1]
            if a.overlaps(b) and a.intersection(a, b).width > 1 and a.intersection(a, b).height > 1:
                hits.append((boxes[i][0], boxes[j][0]))
    return hits

LOG = []
def save(fig, name):
    hits = collisions(fig); LOG.append((name, len(hits), '; '.join(f'{a} / {b}' for a, b in hits[:6])))
    for ext, kw in [('pdf', {}), ('svg', {}), ('png', {'dpi': 300}), ('tiff', {'dpi': 600, 'pil_kwargs': {'compression': 'tiff_lzw'}})]:
        md = {'Creator': None, 'Producer': None} if ext == 'pdf' else ({'Software': None} if ext == 'png' else None)
        fig.savefig(os.path.join(FIG, f'{name}.{ext}'), metadata=md, **kw)
    plt.close(fig)

# =============== Figure 1: where changes occur, mirrored by direction ===============
R8 = pd.read_csv(f'{RES}/R8_threshold_map.csv')
bands = list(R8.band.unique())
blab = [b.strip('[)').replace(',', '-') for b in bands]
blab = [f'{int(a)}-{int(b) - 1}' if b != 'Inf' else f'≥{int(a)}' for a, b in (x.split('-') for x in blab)]
fig, axs = plt.subplots(1, 2, figsize=(178 * MM, 92 * MM), sharey=True, gridspec_kw={'wspace': 0.06})
win = [bands.index(b) for b in bands if b.startswith('[45') or b.startswith('[50') or b.startswith('[55') or b.startswith('[60') or b.startswith('[65') or b.startswith('[70')]
for ax, sv, lt, ttl in [(axs[0], S1, 'A', 'NHANES 1999-2002 (main survey)'), (axs[1], S3, 'B', 'NHANES III 1988-1994 (second survey)')]:
    d = R8[R8.cohort == sv].reset_index(drop=True); x = np.arange(len(d))
    ax.axvspan(min(win) - .5, max(win) + .5, color=BAND, zorder=0, lw=0)
    ax.axvline(min(win) + 2.5, color=REF, lw=0.6, ls=(0, (3, 2)), zorder=1)
    ax.axhline(0, color=INK, lw=0.6, zorder=1)
    for i in range(len(d)):
        if d.n_newly[i] > 0:
            ax.plot([x[i]] * 2, [d.newly_lo[i], d.newly_hi[i]], color=NAVY, lw=0.8, zorder=2)
            ax.plot(x[i], d.newly_pct[i], 'o', ms=5, color=NAVY, mfc='white', mew=1.1, zorder=3)
            ax.text(x[i], d.newly_hi[i] + 2.5, f'{int(d.n_newly[i])}', ha='center', va='bottom', fontsize=8, color=SEC)
        if d.n_nolonger[i] > 0:
            ax.plot([x[i]] * 2, [-d.nolonger_lo[i], -d.nolonger_hi[i]], color=NAVY, lw=0.8, zorder=2)
            ax.plot(x[i], -d.nolonger_pct[i], 's', ms=5, color=NAVY, zorder=3)
            ax.text(x[i], -d.nolonger_hi[i] - 2.5, f'{int(d.n_nolonger[i])}', ha='center', va='top', fontsize=8, color=SEC)
    ax.text(min(win) + 1, 70, 'KDIGO 2012', ha='center', va='bottom', fontsize=8)
    ax.text(min(win) + 4, 70, 'Shlipak', ha='center', va='bottom', fontsize=8)
    ax.text(min(win) + 2.5, 79, 'Combined window', ha='center', va='bottom', fontsize=8, fontweight='bold')
    ax.set_xticks(x); ax.set_xticklabels(blab, rotation=45, ha='right', rotation_mode='anchor')
    ax.set_xlim(-.6, len(d) - .4); ax.set_ylim(-80, 90)
    ax.set_title(ttl, fontsize=8, loc='left', pad=4)
    if sv == S3: ax.tick_params(axis='y', length=0)
axs[0].set_yticks([-75, -50, -25, 0, 25, 50, 75]); axs[0].set_yticklabels(['75', '50', '25', '0', '25', '50', '75'])
axs[0].set_ylabel('Adults in the band whose CKD status changes, %')
axs[0].text(-0.5, 60, 'Newly meet CKD\ncriteria', fontsize=8, va='center', ha='left')
axs[0].text(-0.5, -60, 'No longer meet\nCKD criteria', fontsize=8, va='center', ha='left')
fig.text(0.53, 0.035, 'Creatinine-based eGFR band, mL/min/1.73 m², adults with UACR <30 mg/g', ha='center', fontsize=8)
letter(None, 'A', 0.005, 0.985, fig); letter(None, 'B', 0.535, 0.985, fig)
fig.subplots_adjust(left=0.09, right=0.99, top=0.9, bottom=0.2)
save(fig, 'Figure1_where_changes_occur')

# =============== Figure 2: workload against yield, and tests per change ===============
R1 = pd.read_csv(f'{RES}/R1_rules_head_to_head.csv')
fig = plt.figure(figsize=(178 * MM, 100 * MM))
axA = fig.add_axes([0.075, 0.2, 0.36, 0.69]); axB = fig.add_axes([0.645, 0.2, 0.18, 0.69])
# A: scatter of yield against workload; the two surveys of each rule are joined by a thin line
LAB = {'NICE': (1.1, 19, 'left'), 'Shlipak': (14, 47, 'left'), 'Lees': (14, 61, 'left'), 'Peralta': (14, 34, 'left'),
       'Union': (15, 84, 'left'), 'Everyone': (78, 101.5, 'right')}
for r in RULES:
    P = {}
    for sv, col, mk, mfc, _ in SV:
        P[sv] = R1[(R1.cohort == sv) & (R1.short == r)].iloc[0]
    axA.plot([P[S1].tested_pct, P[S3].tested_pct], [P[S1].found_pct, P[S3].found_pct], color='#B9B9B4', lw=0.8, zorder=1)
    for sv, col, mk, mfc, _ in SV:
        q = P[sv]
        if r != 'Everyone': axA.plot([q.tested_pct] * 2, [q.found_lo, q.found_hi], color=col, lw=0.7, zorder=2)
        axA.plot(q.tested_pct, q.found_pct, mk, ms=5, color=col, mfc=mfc, mew=1.1, zorder=3)
    lx, ly, ha = LAB[r]
    axA.text(lx, ly, NAME[r], ha=ha, va='bottom' if r == 'Everyone' else 'center', fontsize=8, fontweight='bold' if r == 'Union' else 'normal')
    if r in ('NICE', 'Shlipak', 'Lees', 'Peralta'):
        q = P[S1]; tx = lx * 0.93 if ha == 'left' else lx * 1.07
        if r == 'NICE': axA.plot([q.tested_pct, 1.6], [q.found_lo - 1, ly + 3], color=SEC, lw=0.4, zorder=1)
        else: axA.plot([q.tested_pct * 1.1, tx], [q.found_pct, ly], color=SEC, lw=0.4, zorder=1)
axA.set_xscale('log'); axA.set_xticks([1, 2, 5, 10, 20, 50, 100]); axA.set_xticklabels(['1', '2', '5', '10', '20', '50', '100']); axA.minorticks_off()
axA.set_xlim(1, 130); axA.set_ylim(0, 108); axA.set_yticks([0, 25, 50, 75, 100])
axA.set_xlabel('Adults tested, % (log scale)'); axA.set_ylabel('CKD-status changes found, %')
axA.axhline(100, color=REF, lw=0.5, ls=(0, (3, 2)), zorder=0)
# B: tests per change with values printed beside each row
ylev = {r: len(RULES) - 1 - k for k, r in enumerate(RULES)}
axB.axhspan(ylev['Union'] - .45, ylev['Union'] + .45, color=BAND, lw=0, zorder=0)
from matplotlib.transforms import blended_transform_factory as btf
tr = btf(axB.transAxes, axB.transData)
for r in RULES:
    for (sv, col, mk, mfc, _), off in zip(SV, (.17, -.17)):
        q = R1[(R1.cohort == sv) & (R1.short == r)].iloc[0]; y = ylev[r] + off
        axB.plot([q.tpc_lo, q.tpc_hi], [y, y], color=col, lw=0.8); axB.plot(q.tpc, y, mk, ms=4.5, color=col, mfc=mfc, mew=1.1)
        axB.text(1.05, y, f'{q.tpc:.1f} ({q.tpc_lo:.1f}-{q.tpc_hi:.1f})', transform=tr, fontsize=8, va='center', ha='left',
                 clip_on=False, fontweight='bold' if r == 'Union' else 'normal')
axB.text(1.05, len(RULES) - .35, 'Tests per change\n(95% CI)', transform=tr, fontsize=8, fontweight='bold', va='bottom', ha='left', clip_on=False)
axB.set_yticks([ylev[r] for r in RULES]); axB.set_yticklabels([NAME[r] for r in RULES])
for t, r in zip(axB.get_yticklabels(), RULES):
    if r == 'Union': t.set_fontweight('bold')
axB.set_ylim(-.6, len(RULES) - .4); axB.tick_params(axis='y', length=0); axB.spines['left'].set_visible(False)
axB.set_xscale('log'); axB.set_xticks([2, 5, 10, 20, 50, 100]); axB.set_xticklabels(['2', '5', '10', '20', '50', '100']); axB.minorticks_off(); axB.set_xlim(1.6, 130)
axB.set_xlabel('Tests per change found (log scale)')
letter(None, 'A', 0.005, 0.99, fig); letter(None, 'B', 0.47, 0.99, fig)
h = [Line2D([], [], color=c, marker=m, ms=4.5, mfc=f, mew=1.1, lw=0.8, label=l) for _, c, m, f, l in SV]
fig.legend(handles=h, loc='lower center', ncol=2, bbox_to_anchor=(0.5, -0.005), fontsize=8, handlelength=1.6)
save(fig, 'Figure2_workload_and_yield')

# =============== Figure 3: KDIGO risk heat maps ===============
R5 = pd.read_csv(f'{RES}/R5b_kdigo_risk_reclassification.csv'); R5 = R5[R5.risk_cr != 'ANY']
R5c = pd.read_csv(f'{RES}/R5c_kdigo_risk_change_found.csv')
LV = ['Low', 'Moderately increased', 'High', 'Very high']; LS = ['Low', 'Moderate', 'High', 'Very high']
CMAP = LinearSegmentedColormap.from_list('g', ['#F4F4F2', '#D2D2CE', '#AEAEA9', '#848480', '#55575A', '#23262A'])
def shade(v): return min(np.log10(max(v, 0.3)) / 2, 1) * 0.5 + 0.5 * min(v / 100, 1)
def heat(sv, name):
    fig, axs = plt.subplots(2, 3, figsize=(178 * MM, 142 * MM))
    for k, (ax, r) in enumerate(zip(axs.flat, RULES)):
        d = R5[(R5.cohort == sv) & (R5.short == r)]
        M = np.zeros((4, 4)); N = np.zeros((4, 4), int)
        for _, q in d.iterrows():
            i, j = LV.index(q.risk_cr), LV.index(q.risk_crcys); M[i, j] = q.pct_of_tested; N[i, j] = q.n
        for i in range(4):
            for j in range(4):
                if N[i, j] == 0:
                    ax.add_patch(Rectangle((j, 3 - i), 1, 1, fc='white', ec='#E2E2DF', lw=0.6)); continue
                v = shade(M[i, j]); ax.add_patch(Rectangle((j, 3 - i), 1, 1, fc=CMAP(v), ec='white', lw=1.2))
                txt = (f'{M[i, j]:.1f}' if M[i, j] >= 0.95 else '<1') + ('*' if N[i, j] < 30 else '')
                ax.text(j + .5, 3 - i + .5, txt, ha='center', va='center', fontsize=8, color='white' if v > 0.62 else INK)
        for kk in range(4): ax.add_patch(Rectangle((kk, 3 - kk), 1, 1, fill=False, ec=INK, lw=0.7))
        ax.set_xlim(0, 4); ax.set_ylim(0, 4); ax.set_aspect('equal')
        ax.set_xticks(np.arange(4) + .5); ax.set_xticklabels(LS, rotation=35, ha='right', rotation_mode='anchor')
        ax.set_yticks(np.arange(4) + .5); ax.set_yticklabels(LS[::-1] if k % 3 == 0 else [])
        for s_ in ['left', 'bottom']: ax.spines[s_].set_visible(False)
        ax.tick_params(length=0)
        fc_ = R5c[(R5c.cohort == sv) & (R5c.short == r)].iloc[0]
        ax.set_title(f'{NAME[r]}, n = {int(d.n.sum()):,}\nFinds {fc_.found_pct:.1f}% of risk changes', fontsize=8, loc='left', pad=3,
                     fontweight='bold' if r == 'Union' else 'normal')
        ax.text(-0.02, 1.27, 'ABCDEF'[k], transform=ax.transAxes, fontsize=10, fontweight='bold', ha='right', va='bottom')
    for ax in axs[:, 0]: ax.set_ylabel('KDIGO risk with eGFRcr')
    for ax in axs[1, :]: ax.set_xlabel('KDIGO risk with eGFRcr-cys')
    fig.subplots_adjust(left=0.1, right=0.99, top=0.9, bottom=0.235, wspace=0.12, hspace=0.62)
    cax = fig.add_axes([0.62, 0.03, 0.3, 0.018])
    grad = np.linspace(0, 1, 256)[None, :]; cax.imshow(grad, aspect='auto', cmap=CMAP, extent=(0, 1, 0, 1))
    ticks = [1, 5, 10, 25, 50, 100]; cax.set_xticks([shade(t) for t in ticks]); cax.set_xticklabels([str(t) for t in ticks]); cax.set_yticks([])
    for s_ in cax.spines.values(): s_.set_visible(False)
    cax.tick_params(length=2)
    fig.text(0.62, 0.058, 'Weighted % of tested adults', ha='left', va='bottom', fontsize=8)
    fig.text(0.1, 0.058, 'Cells above the outlined diagonal: higher risk with eGFRcr-cys', ha='left', va='bottom', fontsize=8)
    fig.text(0.1, 0.039, 'Cells below the outlined diagonal: lower risk with eGFRcr-cys', ha='left', va='center', fontsize=8)
    save(fig, name)
heat(S1, 'Figure3_KDIGO_risk_reclassification_NHANES1999_2002')
heat(S3, 'eFigure2_KDIGO_risk_reclassification_NHANESIII')

# =============== Figure 4: forest table, all-cause and cardiovascular death ===============
R2 = pd.read_csv(f'{RES}/R2_within_rule_mortality.csv')
ROWS = ['NICE', 'Shlipak', 'Lees', 'Peralta', 'Union']
SUB = {'NICE': '≥60 = no longer meet CKD', 'Shlipak': '<60 = newly meet CKD'}
Y = {r: -1.7 * k for k, r in enumerate(ROWS)}
ytop, ybot = 0.55, Y['Union'] - 1.15
fig = plt.figure(figsize=(178 * MM, 96 * MM))
B, H = 0.2, 0.68
span = ytop + 1.6 - ybot
axT = fig.add_axes([0.0, B, 1.0, H]); axT.axis('off'); axT.set_xlim(0, 178); axT.set_ylim(ybot, ytop + 1.6)
hA = H * (ytop - ybot) / span
axA = fig.add_axes([75 / 178, B, 26 / 178, hA]); axC = fig.add_axes([128 / 178, B, 24 / 178, hA])
for ax in (axA, axC):
    ax.set_ylim(ybot, ytop); ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.set_xscale('log'); ax.set_xticks([0.5, 1, 2, 4]); ax.set_xticklabels(['0.5', '1', '2', '4']); ax.minorticks_off(); ax.set_xlim(0.4, 7)
    ax.axvline(1, color=REF, lw=0.6, zorder=0); ax.set_facecolor('none')
axA.set_xlabel('All-cause death, HR'); axC.set_xlabel('Cardiovascular death, HR')
hy = ytop + 1.0
for x, t, ha in [(1, 'Testing rule', 'left'), (44, 'Survey', 'left'), (73, 'Deaths', 'right'),
                 (102, 'HR (95% CI)', 'left'), (154, 'HR (95% CI)', 'left')]:
    axT.text(x, hy, t, fontsize=8, fontweight='bold', ha=ha, va='center')
axT.text(73, hy - 0.6, 'all-cause, <60 / ≥60', fontsize=8, ha='right', va='center', color=SEC)
for r in ROWS:
    yy = Y[r]
    if r == 'Union': axT.add_patch(Rectangle((0, yy - 1.0), 178, 1.35, fc=BAND, ec='none', zorder=0))
    axT.text(1, yy, NAME[r], fontsize=8, va='center', fontweight='bold' if r == 'Union' else 'normal')
    if r in SUB: axT.text(1, yy - 0.6, SUB[r], fontsize=8, va='center', color=SEC)
    for (sv, col, mk, mfc, _), off in zip(SV, (0, -0.6)):
        yl = yy + off
        axT.text(44, yl, '1999-2002' if sv == S1 else 'III', fontsize=8, va='center')
        q0 = R2[(R2.cohort == sv) & (R2.short == r) & (R2.outcome == 'death')].iloc[0]
        axT.text(73, yl, f'{int(q0.events_low)} / {int(q0.events_high)}', fontsize=8, va='center', ha='right')
        for ax, oc, xt in [(axA, 'death', 102), (axC, 'death_cvd', 154)]:
            q = R2[(R2.cohort == sv) & (R2.short == r) & (R2.outcome == oc)].iloc[0]
            ax.plot([q.lo, q.hi], [yl, yl], color=col, lw=0.8); ax.plot(q.HR, yl, mk, ms=4.5, color=col, mfc=mfc, mew=1.1)
            axT.text(xt, yl, f'{q.HR:.2f} ({q.lo:.2f}-{q.hi:.2f})', fontsize=8, va='center', ha='left')
h = [Line2D([], [], color=c, marker=m, ms=4.5, mfc=f, mew=1.1, lw=0.8, label=l) for _, c, m, f, l in SV]
fig.legend(handles=h, loc='lower center', ncol=2, bbox_to_anchor=(0.5, -0.005), fontsize=8, handlelength=1.6)
save(fig, 'Figure4_mortality_forest')

pd.DataFrame(LOG, columns=['figure', 'text_collisions', 'pairs']).to_csv(f'{FIG}/collision_report_main.csv', index=False)
print(pd.DataFrame(LOG, columns=['figure', 'text_collisions', 'pairs']).to_string())
