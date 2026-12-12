"""First pass of all figures (eFigures 1-3 and drafts of the main figures). Reads saved result CSVs only.
Usage: python3 code/figures/supplement_figures.py <results dir> <figure dir>"""
import sys, os, logging, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D

RES, FIG = sys.argv[1], sys.argv[2]
logging.getLogger('matplotlib.font_manager').setLevel(logging.ERROR)
INK, SEC, REF, FILL = '#1A1A1A', '#6E6E68', '#7C7A75', '#F2F2F0'
SLATE, ORANGE = '#2E4A5C', '#C47A3A'
RAMP = ['#FFFFFF', '#EDEDEB', '#D2D2CE', '#AEAEA9', '#848480', '#55575A', '#23262A']
MM = 1 / 25.4
plt.rcParams.update({'font.family': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 8, 'axes.labelsize': 8,
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'axes.linewidth': 0.5, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
    'xtick.major.size': 2.4, 'ytick.major.size': 2.4, 'xtick.direction': 'out', 'ytick.direction': 'out',
    'axes.spines.top': False, 'axes.spines.right': False, 'text.color': INK, 'axes.labelcolor': INK,
    'xtick.color': INK, 'ytick.color': INK, 'axes.edgecolor': INK, 'pdf.fonttype': 42, 'ps.fonttype': 42,
    'svg.fonttype': 'none', 'axes.unicode_minus': False, 'legend.frameon': False})
S1, S3 = 'NHANES 1999-2002', 'NHANES III 1988-1994'
LAB1, LAB3 = 'NHANES 1999-2002 (main survey)', 'NHANES III 1988-1994 (second survey)'
RULES = ['NICE', 'Shlipak', 'Lees', 'Peralta', 'Union', 'Everyone']
RLAB = {'NICE': 'KDIGO 2012 / NICE\neGFRcr 45-59, UACR <30', 'Shlipak': 'Shlipak 2013\neGFRcr 60-74, UACR <30',
        'Lees': 'Lees and Shlipak 2022\nage >65, eGFRcr 45-74', 'Peralta': 'Peralta 2015 score\nage >=45, eGFRcr >60, top 22%',
        'Union': 'Combined window\neGFRcr 45-74, UACR <30', 'Everyone': 'Test everyone'}
RLAB = {k: v.replace('>=', '≥') for k, v in RLAB.items()}

def panel_letter(ax, s, x=-0.02, y=1.04):
    ax.text(x, y, s, transform=ax.transAxes, fontsize=9, fontweight='bold', ha='right', va='bottom')

def collisions(fig):
    fig.canvas.draw(); r = fig.canvas.get_renderer(); boxes = []
    for t in fig.findobj(matplotlib.text.Text):
        if t.get_visible() and t.get_text().strip():
            if t.get_rotation() not in (0, 0.0, 90, 90.0): continue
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
    hits = collisions(fig)
    LOG.append((name, len(hits), '; '.join(f'{a} / {b}' for a, b in hits[:6])))
    for ext, kw in [('pdf', {}), ('svg', {}), ('png', {'dpi': 300}), ('tiff', {'dpi': 600, 'pil_kwargs': {'compression': 'tiff_lzw'}})]:
        fig.savefig(os.path.join(FIG, f'{name}.{ext}'), metadata=({'Creator': None, 'Producer': None} if ext == 'pdf' else ({'Software': None} if ext == 'png' else None)), **kw)
    plt.close(fig)

R1 = pd.read_csv(f'{RES}/R1_rules_head_to_head.csv')

# ---------- Figure 1: flow ----------
fl = pd.read_csv(f'{RES}/flow.csv')
fig, ax = plt.subplots(figsize=(178 * MM, 112 * MM)); ax.axis('off'); ax.set_xlim(0, 178); ax.set_ylim(0, 112); ax.set_position([0, 0, 1, 1])
st = list(fl.step.unique())
for sv, title, x0 in [(S1, LAB1, 1), (S3, LAB3, 90)]:
    d = fl[fl.survey == sv].set_index('step')['n']; n = [d[k] for k in st]
    ax.text(x0 + 43, 107, title, ha='center', va='center', fontsize=8, fontweight='bold')
    main = [(f'Cystatin C measured in\nstored surplus serum\nn = {n[0]:,}', 92), (f'Analytic cohort:\nadults 20 years or older\nn = {n[4]:,}', 52),
            (f'Mortality analyses:\nlinked through 2019,\ncomplete covariates\nn = {n[6]:,}', 10)]
    for txt, y in main:
        h = 18 if txt.count('\n') == 3 else 15
        ax.add_patch(FancyBboxPatch((x0 + 1, y - h / 2), 42, h, boxstyle='round,pad=0,rounding_size=1.2', fc=FILL, ec=INK, lw=0.5))
        ax.text(x0 + 22, y, txt, ha='center', va='center', fontsize=8, linespacing=1.25)
    for y1, y2 in [(84.5, 59.5), (44.5, 19)]:
        ax.annotate('', xy=(x0 + 22, y2), xytext=(x0 + 22, y1), arrowprops=dict(arrowstyle='-|>', lw=0.5, color=INK, mutation_scale=7))
    ex = [('Excluded', None), ('Younger than 20 years', n[0] - n[1]), ('Pregnant', n[1] - n[2]), ('Missing creatinine', None),
          ('  or urine ACR', n[2] - n[3]), ('eGFRcr below 15', n[3] - n[4])]
    ax.add_patch(Rectangle((x0 + 47, 61), 39, 22, fc='white', ec=INK, lw=0.5)); ax.plot([x0 + 22, x0 + 47], [72, 72], color=INK, lw=0.5)
    for k, (t, v) in enumerate(ex):
        ax.text(x0 + 49, 80.5 - k * 3.6, t + ('' if v is None else f': {v:,}'), fontsize=8, va='center', fontweight='bold' if k == 0 else 'normal')
    ax.add_patch(Rectangle((x0 + 47, 25), 39, 14, fc='white', ec=INK, lw=0.5)); ax.plot([x0 + 22, x0 + 47], [32, 32], color=INK, lw=0.5)
    ax.text(x0 + 49, 36, 'Excluded', fontsize=8, va='center', fontweight='bold')
    ax.text(x0 + 49, 32, f'Not eligible for linkage: {n[4] - n[5]:,}', fontsize=8, va='center')
    ax.text(x0 + 49, 28.4, f'Missing a covariate: {n[5] - n[6]:,}', fontsize=8, va='center')
save(fig, 'eFigure1_flow')

# ---------- Figure 2: where changes happen ----------
R8 = pd.read_csv(f'{RES}/R8_threshold_map.csv')
bl = ['15-29', '30-44', '45-49', '50-54', '55-59', '60-64', '65-69', '70-74', '75-79', '80-89', '≥90']
fig, axs = plt.subplots(1, 2, figsize=(178 * MM, 78 * MM), sharey=True)
for ax, sv, lt, title in [(axs[0], S1, 'a', LAB1), (axs[1], S3, 'b', LAB3)]:
    d = R8[R8.cohort == sv].reset_index(drop=True); x = np.arange(len(d))
    for i in range(len(d)):
        if d.n_nolonger[i] > 0:
            ax.plot([x[i] - .12] * 2, [d.nolonger_lo[i], d.nolonger_hi[i]], color=SLATE, lw=0.8)
            ax.plot(x[i] - .12, d.nolonger_pct[i], 's', ms=4.5, color=SLATE)
        if d.n_newly[i] > 0:
            ax.plot([x[i] + .12] * 2, [d.newly_lo[i], d.newly_hi[i]], color=ORANGE, lw=0.8)
            ax.plot(x[i] + .12, d.newly_pct[i], 'o', ms=4.5, mfc='white', mec=ORANGE, mew=1)
    for (a, b, lab, yy) in [(2, 4, 'KDIGO / NICE', 90), (5, 7, 'Shlipak', 90), (2, 7, 'Combined window', 101)]:
        ax.plot([a - .4, b + .4], [yy, yy], color=INK, lw=0.6); ax.plot([a - .4] * 2, [yy - 2, yy], color=INK, lw=0.6); ax.plot([b + .4] * 2, [yy - 2, yy], color=INK, lw=0.6)
        ax.text((a + b) / 2, yy + 1.5, lab, ha='center', va='bottom', fontsize=8)
    ax.axvspan(1.5, 7.5, color=FILL, zorder=0, lw=0)
    ax.set_xticks(x); ax.set_xticklabels(bl, rotation=45, ha='right', rotation_mode='anchor')
    ax.set_ylim(0, 112); ax.set_yticks([0, 20, 40, 60, 80, 100]); ax.set_xlim(-.6, len(d) - .4)
    ax.set_title(title, fontsize=8, loc='left', pad=4); panel_letter(ax, lt, x=-0.06 if lt == 'a' else -0.02, y=1.0)
axs[0].set_ylabel('Adults in band whose CKD status changes, %')
h = [Line2D([], [], color=SLATE, marker='s', ms=4.5, lw=0.8, label='No longer meets CKD criteria with eGFRcr-cys'),
     Line2D([], [], color=ORANGE, marker='o', ms=4.5, mfc='white', mew=1, lw=0.8, label='Newly meets CKD criteria with eGFRcr-cys')]
fig.legend(handles=h, loc='lower center', ncol=2, bbox_to_anchor=(0.5, -0.01), fontsize=8, handlelength=1.6)
fig.tight_layout(rect=(0, 0.11, 1, 1)); fig.text(0.53, 0.085, 'Creatinine eGFR band, mL/min/1.73 m\u00b2 (adults with UACR <30 mg/g)', ha='center', fontsize=8)
save(fig, 'Figure1_where_changes_occur')

# ---------- Figure 3 (main): workload and yield ----------
fig, axs = plt.subplots(1, 3, figsize=(178 * MM, 92 * MM), sharey=True, gridspec_kw={'width_ratios': [1, 1.15, 1.15], 'wspace': 0.12})
yy = {r: len(RULES) - 1 - i for i, r in enumerate(RULES)}
specs = [('tested', 'Adults tested, %', 'log', [1, 3, 10, 30, 100], (1, 140)),
         ('found', 'CKD status changes found, %', 'lin', [0, 25, 50, 75, 100], (0, 104)),
         ('tpc', 'Tests per change found', 'log', [2, 5, 10, 20, 50, 100], (1.8, 130))]
for k, (ax, (v, xl, sc, ticks, lim)) in enumerate(zip(axs, specs)):
    for r in RULES:
        if r == 'Union': ax.axhspan(yy[r] - .45, yy[r] + .45, color=FILL, zorder=0, lw=0)
        for sv, off, col, mk, mfc in [(S1, .14, SLATE, 's', SLATE), (S3, -.14, ORANGE, 'o', 'white')]:
            row = R1[(R1.cohort == sv) & (R1.short == r)].iloc[0]
            est, lo, hi = row[f'{v}_pct' if v != 'tpc' else 'tpc'], row[f'{v}_lo'], row[f'{v}_hi']
            if not (v != 'tpc' and r == 'Everyone'):
                ax.plot([lo, hi], [yy[r] + off] * 2, color=col, lw=0.8)
            ax.plot(est, yy[r] + off, mk, ms=4.5, color=col, mfc=mfc, mew=1)
    if sc == 'log': ax.set_xscale('log')
    ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks]); ax.minorticks_off(); ax.set_xlim(*lim)
    ax.set_xlabel(xl); panel_letter(ax, 'abc'[k], x=0.0, y=1.02)
    if k: ax.tick_params(axis='y', length=0)
axs[0].set_yticks([yy[r] for r in RULES]); axs[0].set_yticklabels([RLAB[r] for r in RULES]); axs[0].set_ylim(-.6, len(RULES) - .4)
h = [Line2D([], [], color=SLATE, marker='s', ms=4.5, lw=0.8, label=LAB1), Line2D([], [], color=ORANGE, marker='o', ms=4.5, mfc='white', mew=1, lw=0.8, label=LAB3)]
fig.legend(handles=h, loc='lower center', ncol=2, bbox_to_anchor=(0.6, -0.01), fontsize=8, handlelength=1.6)
fig.subplots_adjust(left=0.24, right=0.985, top=0.93, bottom=0.2); save(fig, 'Figure2_workload_and_yield')

# ---------- Figure 4: KDIGO G x A risk reclassification heat maps ----------
R5 = pd.read_csv(f'{RES}/R5b_kdigo_risk_reclassification.csv'); R5 = R5[R5.risk_cr != 'ANY']
LV = ['Low', 'Moderately increased', 'High', 'Very high']; LS = ['Low', 'Moderate', 'High', 'Very high']
def heat(sv, name, title_note):
    fig, axs = plt.subplots(2, 3, figsize=(178 * MM, 128 * MM))
    bounds = [0.0001, 1, 5, 10, 25, 50, 101]
    for ax, r in zip(axs.flat, RULES):
        d = R5[(R5.cohort == sv) & (R5.short == r)]
        M = np.zeros((4, 4)); N = np.zeros((4, 4), int)
        for _, q in d.iterrows():
            i, j = LV.index(q.risk_cr), LV.index(q.risk_crcys); M[i, j] = q.pct_of_tested; N[i, j] = q.n
        for i in range(4):
            for j in range(4):
                lvl = 0 if N[i, j] == 0 else 1 + int(np.searchsorted(bounds, M[i, j], side='right') - 1)
                lvl = min(max(lvl, 0), 6); fc = RAMP[lvl]
                ax.add_patch(Rectangle((j, 3 - i), 1, 1, fc=fc, ec='white', lw=1.2))
                if N[i, j] > 0:
                    txt = f'{M[i, j]:.1f}' if M[i, j] >= 0.95 else '<1'
                    if N[i, j] < 30: txt += '*'
                    ax.text(j + .5, 3 - i + .5, txt, ha='center', va='center', fontsize=8, color='white' if lvl >= 5 else INK)
        for k in range(4): ax.add_patch(Rectangle((k, 3 - k), 1, 1, fill=False, ec=INK, lw=0.6))
        ax.set_xlim(0, 4); ax.set_ylim(0, 4); ax.set_aspect('equal')
        ax.set_xticks(np.arange(4) + .5); ax.set_xticklabels(LS, rotation=40, ha='right', rotation_mode='anchor')
        ax.set_yticks(np.arange(4) + .5); ax.set_yticklabels(LS[::-1])
        for s in ['left', 'bottom']: ax.spines[s].set_visible(False)
        ax.tick_params(length=0)
        nt = int(d.n.sum()); ax.set_title(RLAB[r].split('\n')[0] + f' (n = {nt:,})', fontsize=8, loc='left', pad=3)
    for ax in axs[:, 0]: ax.set_ylabel('KDIGO risk, creatinine eGFR')
    for ax in axs[1, :]: ax.set_xlabel('KDIGO risk, eGFRcr-cys')
    fig.tight_layout(h_pad=1.2, w_pad=0.6, rect=(0, 0.06, 1, 1))
    cax = fig.add_axes([0.3, 0.012, 0.4, 0.022]); cax.axis('off')
    labs = ['<1', '1-4.9', '5-9.9', '10-24.9', '25-49.9', '≥50']
    for k, (c, l) in enumerate(zip(RAMP[1:], labs)):
        cax.add_patch(Rectangle((k, 0), 1, 1, fc=c, ec=INK if k == 0 else c, lw=0.3)); cax.text(k + .5, -0.25, l, ha='center', va='top', fontsize=8)
    cax.set_xlim(0, 6); cax.set_ylim(-1.6, 1)
    cax.text(-0.15, 0.5, '% of adults the strategy tests', ha='right', va='center', fontsize=8)
    save(fig, name)
heat(S1, 'Figure3_KDIGO_risk_reclassification_NHANES1999_2002', LAB1)
heat(S3, 'eFigure2_KDIGO_risk_reclassification_NHANESIII', LAB3)

# ---------- Figure 5: mortality forest ----------
R2 = pd.read_csv(f'{RES}/R2_within_rule_mortality.csv'); R2b = pd.read_csv(f'{RES}/R2b_direction_mortality.csv')
rows = [('Within each testing window:\neGFRcr-cys <60 vs ≥60', None)]
for r in ['NICE', 'Shlipak', 'Lees', 'Peralta', 'Union']: rows.append((RLAB[r], ('R2', r)))
rows.append(('By direction of change', None))
cons = R2b.contrast.unique()
rows.append(('Newly meets CKD criteria vs not\n(eGFRcr 60-74, UACR <30)', ('R2b', cons[0])))
rows.append(('No longer meets vs still meets\n(eGFRcr 45-59, UACR <30)', ('R2b', cons[1])))
fig, axs = plt.subplots(1, 2, figsize=(178 * MM, 118 * MM), sharey=True, gridspec_kw={'wspace': 0.08})
ny = len(rows); ypos = {i: ny - 1 - i for i in range(ny)}
for ax, oc, xl, lt in [(axs[0], 'death', 'Hazard ratio, all-cause death', 'a'), (axs[1], 'death_cvd', 'Hazard ratio, cardiovascular death', 'b')]:
    for i, (lab, key) in enumerate(rows):
        if key is None: continue
        for sv, off, col, mk, mfc in [(S1, .15, SLATE, 's', SLATE), (S3, -.15, ORANGE, 'o', 'white')]:
            if key[0] == 'R2': q = R2[(R2.cohort == sv) & (R2.short == key[1]) & (R2.outcome == oc)].iloc[0]
            else: q = R2b[(R2b.cohort == sv) & (R2b.contrast == key[1]) & (R2b.outcome == oc)].iloc[0]
            ax.plot([q.lo, q.hi], [ypos[i] + off] * 2, color=col, lw=0.8); ax.plot(q.HR, ypos[i] + off, mk, ms=4.5, color=col, mfc=mfc, mew=1)
    ax.plot([1, 1], [-.5, ny - 1.5], color=REF, lw=0.6, ls=(0, (3, 2)), zorder=0)
    ax.set_xscale('log'); ax.set_xticks([0.25, 0.5, 1, 2, 4, 8]); ax.set_xticklabels(['0.25', '0.5', '1', '2', '4', '8']); ax.minorticks_off()
    ax.set_xlim(0.2, 9); ax.set_xlabel(xl); panel_letter(ax, lt, x=0.0, y=1.01)
    if lt == 'b': ax.tick_params(axis='y', length=0)
axs[0].set_yticks([ypos[i] for i in range(ny)]); axs[0].set_yticklabels([r[0] for r in rows]); axs[0].set_ylim(-.6, ny - .4)
for t, (lab, key) in zip(axs[0].get_yticklabels(), rows):
    if key is None: t.set_fontweight('bold')
h = [Line2D([], [], color=SLATE, marker='s', ms=4.5, lw=0.8, label=LAB1), Line2D([], [], color=ORANGE, marker='o', ms=4.5, mfc='white', mew=1, lw=0.8, label=LAB3)]
fig.legend(handles=h, loc='lower center', ncol=2, bbox_to_anchor=(0.62, -0.01), fontsize=8, handlelength=1.6)
fig.subplots_adjust(left=0.27, right=0.985, top=0.95, bottom=0.15); save(fig, 'Figure4_mortality_forest')

# ---------- eFigure: subgroups (share found and tests per change, Union vs others) ----------
R7 = pd.read_csv(f'{RES}/R7_subgroups.csv')
sgs = ['Age 20-64', 'Age 65+', 'Men', 'Women', 'Non-Hispanic White', 'Non-Hispanic Black', 'Mexican American', 'Other race or ethnicity']
fig, axs = plt.subplots(1, 2, figsize=(178 * MM, 110 * MM), sharey=True, gridspec_kw={'wspace': 0.08})
rr = ['NICE', 'Shlipak', 'Lees', 'Peralta', 'Union']
mk = {'NICE': 'v', 'Shlipak': '^', 'Lees': 'D', 'Peralta': 'P', 'Union': 's'}
for ax, sv, lt in [(axs[0], S1, 'a'), (axs[1], S3, 'b')]:
    for gi, g in enumerate(sgs):
        y0 = len(sgs) - 1 - gi
        for ri, r in enumerate(rr):
            q = R7[(R7.cohort == sv) & (R7.subgroup == g) & (R7.short == r)]
            if not len(q): continue
            q = q.iloc[0]; y = y0 + 0.3 - ri * 0.15; col = SLATE if r == 'Union' else '#848480'
            sup = q.nchs_found == 'SUPPRESS'
            ax.plot([q.found_lo, q.found_hi], [y, y], color=col, lw=0.6)
            ax.plot(q.found_pct, y, mk[r], ms=3.6, color=col, mfc='white' if sup else col, mew=0.8)
    ax.set_xlim(0, 104); ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xlabel('CKD status changes found, %')
    ax.set_title(LAB1 if sv == S1 else LAB3, fontsize=8, loc='left', pad=4); panel_letter(ax, lt, x=-0.02, y=1.0)
    if lt == 'b': ax.tick_params(axis='y', length=0)
    for gi in range(len(sgs) - 1): ax.axhline(gi + 0.5, color='#D2D2CE', lw=0.4, zorder=0)
axs[0].set_yticks(range(len(sgs))); axs[0].set_yticklabels(sgs[::-1]); axs[0].set_ylim(-.55, len(sgs) - .45)
h = [Line2D([], [], color=SLATE if r == 'Union' else '#848480', marker=mk[r], ms=4, lw=0.6, label=RLAB[r].split('\n')[0]) for r in rr]
h.append(Line2D([], [], color='#848480', marker='o', ms=4, mfc='white', lw=0, label='Open marker: not reliable by NCHS standards'))
fig.legend(handles=h, loc='lower center', ncol=3, bbox_to_anchor=(0.55, -0.01), fontsize=8, handlelength=1.4)
fig.subplots_adjust(left=0.17, right=0.985, top=0.94, bottom=0.2); save(fig, 'eFigure3_subgroups')

pd.DataFrame(LOG, columns=['figure', 'text_collisions', 'pairs']).to_csv(f'{FIG}/collision_report.csv', index=False)
print(pd.DataFrame(LOG, columns=['figure', 'text_collisions', 'pairs']).to_string())
