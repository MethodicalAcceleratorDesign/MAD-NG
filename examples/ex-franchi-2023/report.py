#!/usr/bin/env python3
"""Export MAD-NG examples, plot actual data with gnuplot, and assemble evidence."""
from __future__ import annotations
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess


def read_rows(path):
    return [list(map(float, line.split())) for line in path.read_text().splitlines()
            if line and not line.startswith('#')]


def quoted(value):
    return "'" + str(value).replace('\\', '\\\\').replace("'", "\\'") + "'"


def selected(rows, observable):
    return [r for r in rows if int(r[0]) == observable]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mad', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--reuse-data', action='store_true')
    parser.add_argument('--lhc', action='store_true', help='also export the optional LHC B1 example')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    out = args.output.resolve()
    data, figures = out/'data', out/'figures'
    data.mkdir(parents=True, exist_ok=True)
    figures.mkdir(exist_ok=True)
    gnuplot = shutil.which('gnuplot')
    if not gnuplot:
        parser.error('gnuplot with pdfcairo support is required')
    provenance_file = out/'data-provenance.json'
    if not args.reuse_data:
        binary = args.mad.resolve() if args.mad else None
        binary_hash = hashlib.sha256(binary.read_bytes()).hexdigest() if binary else None
        source_manifest = binary.parent/'source-manifest.json' if binary else None
        snapshot = None
        if source_manifest and source_manifest.exists():
            info = json.loads(source_manifest.read_text())
            if info.get('binary_sha256') == binary_hash:
                snapshot = info.get('commit')
        if not args.mad:
            parser.error('--mad is required to export numerical data')
        environment=os.environ.copy()
        reference_manifest=None
        if args.lhc:
            from reference_data import prepare
            inputs,reference_manifest=prepare(out/'lattice')
            environment['MAD_FRANCHI_LHC']=str(inputs)
        with (out/'export.log').open('w') as log:
            subprocess.run([str(args.mad.resolve()), '-q', str(root/'export.mad'), str(data)],
                           stdout=log, stderr=subprocess.STDOUT, check=True, env=environment)
            if args.lhc:
                subprocess.run([str(args.mad.resolve()), '-q', str(root/'export-lhc.mad'), str(data)],
                               stdout=log, stderr=subprocess.STDOUT, check=True, env=environment)
        if hashlib.sha256(binary.read_bytes()).hexdigest() != binary_hash:
            raise RuntimeError('the executable changed during data export')
        provenance = dict(binary=str(binary), binary_sha256=binary_hash,
                          runtime_snapshot=snapshot, lhc=args.lhc, reference_data=reference_manifest,
                          exporter_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                           for p in root.glob('*.mad')},
                          data_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                                       for p in data.glob('*.tsv')
                                       if args.lhc or not ('lhc' in p.name)})
        provenance_file.write_text(json.dumps(provenance,indent=2)+'\n')
    else:
        if not provenance_file.exists():
            parser.error('--reuse-data requires data-provenance.json from an export run')
        provenance=json.loads(provenance_file.read_text())
        if args.mad and hashlib.sha256(args.mad.read_bytes()).hexdigest()!=provenance['binary_sha256']:
            parser.error('the supplied executable does not match the recorded data')
        if args.lhc and not provenance.get('lhc'):
            parser.error('the recorded data does not include LHC')
        for name,digest in provenance['data_sha256'].items():
            if hashlib.sha256((data/name).read_bytes()).hexdigest()!=digest:
                parser.error('data changed since export: '+name)
    cases = {name: {engine: read_rows(data/f'{name}-{engine}.tsv')
                    for engine in ('cpp', 'lua')}
             for name in ('orbit','jacobian','chromatic','coupling','convergence','thick','fits')}
    plot_data = figures/'data'
    plot_data.mkdir(exist_ok=True)
    for case, engines in cases.items():
        for engine, rows in engines.items():
            with (plot_data/f'{case}-{engine}.tsv').open('w') as f:
                f.write('# observable x reference native alternative\n')
                for row in sorted(rows, key=lambda r: (r[0], r[1])):
                    f.write('\t'.join(f'{v:.17g}' for v in row)+'\n')
    pages = []

    def render(name, commands):
        pdf = figures/f'{name}.pdf'
        header = ["set terminal pdfcairo enhanced color size 8.27in,11.69in font 'Helvetica,9'",
                  'set output '+quoted(pdf), "set datafile separator '\\t'",
                  "set border linewidth 0.7", "set grid back lc rgb '#dddddd' lw 0.4",
                  "set tics out nomirror", "set key font ',7'",
                  "set style line 1 lc rgb '#222222' lw 1.2",
                  "set style line 2 lc rgb '#1261a0' lw 1 pt 7 ps 0.25",
                  "set style line 3 lc rgb '#c66a17' lw 1 dt 3",
                  "set style line 4 lc rgb '#2b8c5a' lw 1 dt 2 pt 5 ps 0.3",
                  'err(x) = abs(x)<1e-16 ? 1e-16 : abs(x)']
        script = figures/f'{name}.gp'
        script.write_text('\n'.join(header+commands+['unset multiplot','unset output'])+'\n')
        subprocess.run([gnuplot, str(script)], check=True)
        pages.append(pdf)

    definitions = [
        ('01-orbit','Orbit response: exact 4D resolvent vs native closed forms','orbit',
         [(1,'R_{xx} [m/rad]'),(2,'R_{xy} [m/rad]'),(3,'R_{yx} [m/rad]'),(4,'R_{yy} [m/rad]')],
         'Finite corrector probes','Analytic resolvent'),
        ('02-jacobian','ORM Jacobian: Eq. (14) and skew response vs mixed TPSA derivatives','jacobian',
         [(1,'dR_{xx}/dK [m^2/rad]'),(2,'dR_{yy}/dK [m^2/rad]'),
          (3,'dR_{xy}/dJ [m^2/rad]'),(4,'dR_{yx}/dJ [m^2/rad]')],
         'FD of ORM in field','Analytic response'),
        ('03-dispersion','Physical-delta dispersion and second-order dispersion','chromatic',
         [(1,'D_x [m]'),(2,'D_y [m]'),(3,'D^{(2)}_x [m]'),(4,'D^{(2)}_y [m]')],
         'Off-energy FD','Analytic formula'),
        ('04-chromatic','Chromatic beta beating and phase advance','chromatic',
         [(5,'(d beta_x/d delta)/beta_x'),(6,'(d beta_y/d delta)/beta_y'),
          (7,'d phi_x/d delta [rad]'),(8,'d phi_y/d delta [rad]')],
         'Off-energy FD','Analytic formula'),
        ('05-coupling','Geometric coupling: first-order RDT formulas and their remainder','coupling',
         [(1,'Re f_{1001}'),(2,'Im f_{1001}'),(3,'Re f_{1010}'),(4,'Im f_{1010}')],
         None,'First-order, converted')]
    summary = []
    for filename, title, case, observables, alternate, reference in definitions:
        cpp, lua = plot_data/f'{case}-cpp.tsv', plot_data/f'{case}-lua.tsv'
        commands = [f'set multiplot layout {len(observables)},2 rowsfirst title {quoted(title)} font ",12" margins 0.13,0.97,0.07,0.92 spacing 0.12,0.055']
        for observable, label in observables:
            rows = selected(cases[case]['cpp'], observable)
            actual_error = max(abs(r[3]-r[2]) for r in rows)
            lua_error = max(abs(r[3]-r[2]) for r in selected(cases[case]['lua'], observable))
            finite = [abs(r[4]-r[2]) for r in rows if math.isfinite(r[4])]
            maximum = max([actual_error,lua_error]+finite)
            upper = 10**math.ceil(math.log10(max(maximum*2,1e-15)))
            summary.append(dict(case=case,observable=observable,label=label,cpp=actual_error,lua=lua_error,
                                alternative=max(finite) if finite else None))
            cond = f'($1=={observable}?$2:1/0)'
            commands += ['unset logscale','set xrange [0:48]','set yrange [*:*]',
                         'set format y "%g"','set xlabel "s [m]"', 'set ylabel '+quoted(label),
                         'set title "Values"','set key top right']
            curves = [f'{quoted(cpp)} using {cond}:3 with lines ls 1 title {quoted(reference)}',
                      f'{quoted(cpp)} using {cond}:4 with points ls 2 title "Native C++"']
            if alternate:
                curves.append(f'{quoted(cpp)} using {cond}:5 with lines ls 4 title {quoted(alternate)}')
            commands.append('plot '+', \\\n'.join(curves))
            commands += ['set logscale y',f'set yrange [1e-16:{upper:.17g}]',
                         'set format y "10^{%L}"','set title "Absolute residuals"',
                         'set ylabel "|value - reference|"','set key top right']
            curves = [f'{quoted(cpp)} using {cond}:(err($4-$3)) with lines ls 2 title "C++ - reference"',
                      f'{quoted(lua)} using {cond}:(err($4-$3)) with lines ls 3 title "Lua - reference"']
            if alternate:
                curves.append(f'{quoted(cpp)} using {cond}:(err($5-$3)) with lines ls 4 title "FD - reference"')
            commands.append('plot '+', \\\n'.join(curves))
        render(filename, commands)

    cpp, lua = plot_data/'convergence-cpp.tsv', plot_data/'convergence-lua.tsv'
    commands = ['set multiplot layout 2,2 rowsfirst title "Asymptotic limits and thick-element corrections" font ",13" margins 0.13,0.97,0.08,0.92 spacing 0.13,0.10',
                'set logscale xy','set xtics ("10^{-4}" 1e-4, "10^{-3}" 1e-3)','set format y "10^{%L}"','set key top left']
    orders = {}
    for observable, expected, label in [(1,2,'ORM linearization remainder'),(2,3,'Coupling RDT remainder (odd skew symmetry)')]:
        rows = selected(cases['convergence']['cpp'],observable)
        anchor = rows[0][3]/rows[0][1]**expected
        x,y = [math.log(r[1]) for r in rows],[math.log(r[3]) for r in rows]
        xbar,ybar=statistics.mean(x),statistics.mean(y)
        slope=sum((a-xbar)*(b-ybar) for a,b in zip(x,y))/sum((a-xbar)**2 for a in x)
        orders[observable]=slope
        commands += ['set xrange [4e-5:3e-3]','set yrange [*:*]', 'set title '+quoted(label),
                     'set xlabel "Perturbation amplitude [1/m]"','set ylabel "Maximum absolute remainder"',
                     f'plot {quoted(cpp)} using ($1=={observable}?$2:1/0):4 with linespoints ls 2 title "C++", \\\n {quoted(lua)} using ($1=={observable}?$2:1/0):4 with linespoints ls 3 title "Lua", \\\n {anchor:.17g}*x**{expected} with lines ls 1 title "epsilon^{expected}; measured p={slope:.3f}"']
    thick = plot_data/'thick-cpp.tsv'
    commands += ['set xtics ("0.05" .05,"0.1" .1,"0.2" .2,"0.4" .4,"0.8" .8,"1.2" 1.2)','set xrange [0.04:1.5]','set yrange [1e-16:*]','set xlabel "Quadrupole length [m]"',
                 'set ylabel "|dQ/dK - integral reference| [m]"',
                 'set title "Thick tune response: midpoint vs mean beta"','set key top left',
                 f'plot {quoted(thick)} using ($1==1?$2:1/0):(err($4-$3)) with linespoints ls 2 title "TPSA x", \\\n {quoted(thick)} using ($1==2?$2:1/0):(err($4-$3)) with linespoints ls 3 title "TPSA y", \\\n {quoted(thick)} using ($1==1?$2:1/0):(err($5-$3)) with linespoints ls 1 title "Midpoint x", \\\n {quoted(thick)} using ($1==2?$2:1/0):(err($5-$3)) with linespoints ls 4 title "Midpoint y"',
                 'set yrange [*:*]','set title "C71 factorization: omitted covariance"',
                 'set xlabel "Quadrupole length [m]"','set ylabel "|joint - factorized| / |joint|"',
                 f'plot {quoted(thick)} using ($1==3?$2:1/0):($5/$3) with linespoints ls 1 title "Independent joint integration"']
    render('06-convergence',commands)

    fit = plot_data/'fits-cpp.tsv'
    commands = ['set multiplot layout 2,1 rowsfirst title "Synthetic error reconstruction: every Twiss call is counted" font ",13" margins 0.13,0.96,0.08,0.92 spacing 0.08,0.12',
                'set logscale y','set xtics 1','set format y "10^{%L}"','set xrange [0.7:10.3]','set yrange [1e-12:*]',
                'set xlabel "Twiss evaluations (including FD probes)"','set ylabel "RMS ORM residual [m/rad]"',
                'set title "Normal/skew quadrupole errors: 24 observations, two unknowns"','set key top right',
                f'plot {quoted(fit)} using ($1==1?$2:1/0):4 with linespoints ls 2 title "TPSA Jacobian", \\\n {quoted(fit)} using ($1==2?$2:1/0):4 with linespoints ls 3 title "FD + Broyden", \\\n 1e-10 with lines ls 1 title "Target"',
                'set xrange [0.8:2.2]','set xtics (1,2)','set yrange [1e-16:*]',
                'set title "Normal/skew sextupole strengths from chromaticity and D2"',
                'set ylabel "RMS weighted residual (unit weights)"',
                f'plot {quoted(fit)} using ($1==3?$2:1/0):4 with linespoints ls 2 title "TPSA Jacobian", \\\n 1e-10 with lines ls 1 title "Target"']
    render('07-correction',commands)

    lhc_summary = []
    lhc_file = data/'jacobian-lhc-cpp.tsv'
    if provenance.get('lhc') and lhc_file.exists():
        lhc = read_rows(lhc_file)
        lhc_plot = plot_data/'jacobian-lhc-cpp.tsv'
        with lhc_plot.open('w') as f:
            f.write('# observable s joint_integral TPSA center_approximation\n')
            for row in sorted(lhc,key=lambda r:(r[0],r[1])):
                f.write('\t'.join(f'{v:.17g}' for v in row)+'\n')
        commands = ['set multiplot layout 4,2 rowsfirst title "LHC B1: thick-source correction over 609 BPMs (zoom 0-2.5 km)" font ",12" margins 0.13,0.97,0.07,0.92 spacing 0.12,0.055']
        for observable,label in [(1,'dR_{xx}/dK [m^2/rad]'),(2,'dR_{yy}/dK [m^2/rad]'),(3,'dR_{xy}/dJ [m^2/rad]'),(4,'dR_{yx}/dJ [m^2/rad]')]:
            rows=selected(lhc,observable)
            den=sum(r[3]**2 for r in rows)
            peak=max(abs(r[3]) for r in rows)
            joint=math.sqrt(sum((r[3]-r[2])**2 for r in rows)/den)
            center=math.sqrt(sum((r[3]-r[4])**2 for r in rows)/den)
            lhc_summary.append(dict(observable=observable,joint_relative_rms=joint,center_relative_rms=center))
            cond=f'($1=={observable}?$2/1000:1/0)'
            commands += ['unset logscale','set xrange [0:2.5]','set yrange [*:*]',
                         'set format y "%g"','set xlabel "s [km]"','set ylabel '+quoted(label),
                         'set title "Values"','set key top right',
                         f'plot {quoted(lhc_plot)} using {cond}:3 with lines ls 1 title "Joint thick integral", \\\n {quoted(lhc_plot)} using {cond}:4 with points ls 2 title "Mixed TPSA derivative", \\\n {quoted(lhc_plot)} using {cond}:5 with lines ls 4 title "Magnet-center approximation"',
                         'set logscale y','set yrange [1e-10:1e-1]','set format y "10^{%L}"',
                         'set ylabel "|TPSA - formula| / peak |TPSA|"','set title "Normalized residuals"',
                         f'plot {quoted(lhc_plot)} using {cond}:(err(($4-$3)/{peak:.17g})) with linespoints ls 2 title "Thick integral", \\\n {quoted(lhc_plot)} using {cond}:(err(($4-$5)/{peak:.17g})) with linespoints ls 4 title "Center approximation"']
        render('08-lhc',commands)

    import reportlab.lib.colors as colors
    from reportlab.lib import pagesizes
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak
    from pypdf import PdfReader,PdfWriter
    styles=getSampleStyleSheet()
    styles['Heading1'].keepWithNext=True;styles['Heading2'].keepWithNext=True
    styles.add(ParagraphStyle(name='SmallEvidence',fontSize=8.5,leading=11,spaceAfter=7))
    cover=out/'reading-notes.pdf'
    flow=[]
    def para(text, style='SmallEvidence'):
        flow.append(Paragraph(text,styles[style]))
    para('MAD-NG / Franchi 2023','Title')
    para('Numerical evidence: reference lattice'+(' and LHC' if args.lhc else ''),'Heading1')
    snapshot_label=(provenance.get('runtime_snapshot') or 'not supplied')[:12]
    para(f'Source runtime snapshot: <b>{snapshot_label}</b>. 6 x 8 m periodic FODO channel; proton total energy 1.2 GeV; method=2. '
         'These figures are computed from exported values, not assertions or illustrative curves. '
         'Dense markers sample existing drifts; they do not change the field model.')
    para('<b>Read values and residuals together.</b> Near-perfect overlays are expected for exact linear/Taylor identities. '
         'First-order coupling formulas have a physical truncation remainder. Off-energy FD has finite-step and cancellation errors. '
         'The residual plots use a display floor of 10^-16; that floor is not a validation tolerance.')
    para('What the numerical comparisons show','Heading2')
    table=[['Quantity','max |C++ - reference|','max |FD - reference|']]
    for case,obs,label in [('orbit',1,'Rxx [m/rad]'),('jacobian',1,'dRxx/dK [m2/rad]'),
                           ('chromatic',1,'Dx [m]'),('chromatic',3,'D2x [m]'),
                           ('chromatic',5,'Relative chromatic beta x'),('chromatic',7,'Chromatic phase x [rad]'),
                           ('coupling',1,'Re f1001 (first order)')]:
        row=next(r for r in summary if r['case']==case and r['observable']==obs)
        table.append([label,f'{row["cpp"]:.3e}',f'{row["alternative"]:.3e}' if row['alternative'] is not None else '-'])
    t=Table(table,colWidths=[220,135,140],repeatRows=1)
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#16324f')),('TEXTCOLOR',(0,0),(-1,0),colors.white),
                          ('FONTSIZE',(0,0),(-1,-1),8),('BOTTOMPADDING',(0,0),(-1,-1),6),('TOPPADDING',(0,0),(-1,-1),6),
                          ('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.HexColor('#f0f4f8'),colors.white]),('VALIGN',(0,0),(-1,-1),'MIDDLE')]))
    flow.append(t);flow.append(Spacer(1,10))
    para(f'Measured asymptotic slopes: ORM remainder <b>{orders[1]:.3f}</b> (expected 2); '
         f'single-skew coupling remainder <b>{orders[2]:.3f}</b> (expected 3 by odd symmetry).')
    if lhc_summary:
        para('LHC B1 application','Heading2')
        for row in lhc_summary:
            para(f'Block {row["observable"]}: relative RMS to TPSA, center approximation {row["center_relative_rms"]:.3e}; joint thick integral {row["joint_relative_rms"]:.3e}.')
        para('609 BPMs, one normal/skew quadrupole source and two thin correctors. All four responses are obtained with two Twiss commands. Figure 8 zooms the first 2.5 km; the raw table covers the full ring.')
    para('<b>Limits:</b> this is an optical periodic channel, not a surveyed ring or a reproduction of the ESRF lattice. '
         'Thin bends generate dispersion without curved-body focusing. Synthetic fringes are disabled. '
         'The extended report adds Hamiltonian and chromatic-coupling checks. The numbered-equation inventory and model assumptions are recorded in coverage.md.')
    flow.append(PageBreak())
    para('Reading the figures and reproducing them','Heading1')
    for title,text in [
      ('1. Orbit response','The analytic reference is a separate 4D affine closed-orbit solve. Native derivatives come from normalizing damaps. '
       'FD uses horizontal/vertical corrector probes of +/-10^-6 rad. All four ORM blocks include a geometric skew source J=0.002 m^-1.'),
      ('2. ORM Jacobian','Diagonal responses use literal Eq. (14); skew responses use the equivalent Green-product identity. '
       'The native result is the mixed corrector x field TPSA coefficient. FD here differentiates an ORM already computed with corrector knobs, '
       'using a field step 10^-5 m^-1. It is not a four-point all-FD mixed derivative.'),
      ('3-4. Chromatic functions','All reference derivatives are in physical delta. Native pt derivatives are converted with the first- and second-order chain rules. '
       'FD uses delta=+/-10^-4. Its dispersion second derivative is especially sensitive to cancellation and higher-order terms.'),
      ('5. Coupling','The lattice-sum formula is first order in the skew field; the plotted convention is f_MAD=-conj(f_paper). '
       'The error is a truncation remainder, not an error estimate for the native coupling routine. The amplitude scan supplies the order test.'),
      ('6. Thick elements and paper audit','The beta-integral formula is compared with a midpoint approximation at fixed integrated gradient. '
       'The C71 panel compares the joint mean in C63 with the product of separate means. A nonzero covariance is not a native MAD-NG failure.'),
      ('7. Correction','The plot includes every expensive Twiss command, including FD probes. The example is small and noise-free. '
       'Its call counts are not a universal performance ranking. CPU times in commands.tsv are diagnostic and can include JIT activity.')]:
        para(title,'Heading2');para(text)
    if lhc_summary:
        para('8. LHC B1','Heading2')
        para('The baseline optics supplies beta and phase. A separate hard-edge source-quadrupole interpolation and joint Green-product integral predict the ORM Jacobian. The magnet-center approximation is shown separately. This tests the thick-source correction on a different lattice; it does not reproduce ESRF figures. Remaining lattice/model effects are retained as residuals, rather than tuned away. Source/corrector names and parameters are exported in lhc-metadata.tsv.')
    para('Files and provenance','Heading2')
    para('data/*.tsv contains all plotted numeric values at 17-digit precision; figures/*.gp contains each plotting command; '
         'figures/*.pdf can be reused as vector figures in the Practical Guide. manifest.json records hashes of the binary, scripts and data. '
         'Run: python3 report.py --mad /path/to/mad-franchi-2023 --output /path/to/results. Dependencies: gnuplot, reportlab, pypdf.')
    para('Paper: Franchi, Liuzzo, Marti, arXiv:1711.06589v4 (4 April 2023). The implementation uses the focusing normalization of C61; '
         'Eq. (9) differs by a factor eight. The separate coverage inventory records each numbered equation and its validation route.')
    SimpleDocTemplate(str(cover),pagesize=pagesizes.A4,rightMargin=35,leftMargin=35,topMargin=35,bottomMargin=35).build(flow)
    writer=PdfWriter()
    writer.append(cover,pages=(0,1))
    for page in pages:writer.append(page)
    writer.append(cover,pages=(1,len(PdfReader(cover).pages)))
    target=out/'franchi-2023-evidence.pdf'
    with target.open('wb') as f:writer.write(f)
    manifest={'runtime_snapshot':provenance.get('runtime_snapshot'),'data_provenance':provenance,
              'summary':summary,'measured_orders':orders,'lhc_summary':lhc_summary,
              'data_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(data.glob('*.tsv'))},
              'suite_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.iterdir()) if p.is_file()},
              'binary':provenance['binary'],'binary_sha256':provenance['binary_sha256']}
    (out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(target)
    for item in summary:print(item)
    print('MEASURED_ORDERS',orders)


if __name__=='__main__':
    main()
