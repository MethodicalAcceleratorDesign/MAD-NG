#!/usr/bin/env python3
"""Reproduce the extended Franchi figures and merge them with the base report."""
from __future__ import annotations
import argparse
import hashlib
import html
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from report import quoted, read_rows, selected


def hashes(paths):
    return {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(paths)}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mad',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--lhc',action='store_true')
    parser.add_argument('--reuse-data',action='store_true')
    parser.add_argument('--reuse-base',action='store_true',help='reuse verified base exports, regenerate the extended studies')
    args=parser.parse_args()
    root=Path(__file__).resolve().parent
    out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
    data=out/'data'/'extra';data.mkdir(parents=True,exist_ok=True)
    figures=out/'figures'/'extra';figures.mkdir(parents=True,exist_ok=True)
    provenance_file=data/'provenance.json'
    source_hashes=hashes(root.glob('*.mad'))
    binary=args.mad.resolve() if args.mad else None
    binary_hash=hashlib.sha256(binary.read_bytes()).hexdigest() if binary else None
    if not args.reuse_data and binary is None:
        parser.error('--mad is required for numerical export')
    command=[sys.executable,str(root/'report.py'),'--output',str(out)]
    if binary and not (args.reuse_data or args.reuse_base):command+=['--mad',str(binary)]
    if args.lhc:command+=['--lhc']
    if args.reuse_data or args.reuse_base:command+=['--reuse-data']
    subprocess.run(command,check=True)
    base=out/'base-evidence.pdf';shutil.copyfile(out/'franchi-2023-evidence.pdf',base)
    if not args.reuse_data:
        environment=os.environ.copy()
        reference_manifest=None
        if args.lhc:
            from reference_data import prepare
            inputs,reference_manifest=prepare(out/'lattice')
            environment['MAD_FRANCHI_LHC']=str(inputs)
        with (out/'export-extra.log').open('w') as log:
            subprocess.run([str(binary),'-q',str(root/'export-extra.mad'),str(data)],
                           stdout=log,stderr=subprocess.STDOUT,check=True,env=environment)
            if args.lhc:
                subprocess.run([str(binary),'-q',str(root/'export-lhc-basis.mad'),str(data)],
                               stdout=log,stderr=subprocess.STDOUT,check=True,env=environment)
        if hashlib.sha256(binary.read_bytes()).hexdigest()!=binary_hash or hashes(root.glob('*.mad'))!=source_hashes:
            raise RuntimeError('executable or examples changed during export')
        provenance={'binary':str(binary),'binary_sha256':binary_hash,
                    'source_sha256':source_hashes,'reference_data':reference_manifest,'data_sha256':hashes(data.glob('*.tsv'))}
        provenance_file.write_text(json.dumps(provenance,indent=2)+'\n')
    else:
        provenance=json.loads(provenance_file.read_text())
        if binary_hash and binary_hash!=provenance['binary_sha256']:
            parser.error('executable does not match the extended data')
        if hashes(data.glob('*.tsv'))!=provenance['data_sha256']:
            parser.error('extended data changed since numerical export')
    gnuplot=shutil.which('gnuplot')
    if not gnuplot:parser.error('gnuplot is required')
    cases={}
    names=['distributed-generators','overlapping-sources','orm-probes','offenergy-fit','offenergy-counts','curvature-domain','joint-calibration','chromatic-basis','canonical-tracking','chromatic-coupling','focusing','sextupole-thick','bends','otm-mean','otm-scan','gnf-api','second-order','distributed-fit','chromatic-brackets','calibration','calibration-svd']
    if args.lhc:names+=['lhc-basis-api','lhc-basis-paper','lhc-basis-generator']
    for name in names:
        cases[name]={}
        for engine in ['cpp','lua']:
            rows=read_rows(data/f'{name}-{engine}.tsv');cases[name][engine]=rows
            if not all(math.isfinite(r[2]) and math.isfinite(r[3]) for r in rows):
                raise ValueError('nonfinite reference/native values: '+name)
            if name=='focusing' and any(sum(math.isfinite(r[4]) for r in selected(rows,obs))!=6 for obs in range(1,5)):
                raise ValueError('exactly six sampled tracking harmonics per observable are required')
            view=figures/f'{name}-{engine}.tsv'
            view.write_text('\n'.join('\t'.join(f'{v:.17g}' for v in row)
                                     for row in sorted(rows,key=lambda r:(r[0],r[1])))+'\n')
    for name,engines in cases.items():
        lua=sorted(engines['lua'],key=lambda r:(r[0],r[1]))
        cpp=sorted(engines['cpp'],key=lambda r:(r[0],r[1]))
        if len(lua)!=len(cpp) or any(a[:2]!=b[:2] or a[3].hex()!=b[3].hex() for a,b in zip(lua,cpp)):
            raise ValueError('native Lua/C++ outputs differ: '+name)
    pages=[]
    def render(name,commands):
        target=figures/f'{name}.pdf'
        header=["set terminal pdfcairo enhanced color size 8.27in,11.69in font 'Helvetica,9'",
                'set output '+quoted(target),"set datafile separator '\\t'",
                'set border linewidth 0.7',"set grid back lc rgb '#dddddd' lw 0.4",
                'set tics out nomirror',"set key font ',7'",
                "set style line 1 lc rgb '#222222' lw 1.2",
                "set style line 2 lc rgb '#1261a0' lw 1 pt 7 ps 0.25",
                "set style line 3 lc rgb '#c66a17' lw 1 dt 3",
                "set style line 4 lc rgb '#2b8c5a' lw 1 dt 2 pt 5 ps 0.6",
                'err(x)=abs(x)<1e-16 ? 1e-16 : abs(x)']
        script=figures/f'{name}.gp'
        script.write_text('\n'.join(header+commands+['unset multiplot','unset output'])+'\n')
        subprocess.run([gnuplot,str(script)],check=True);pages.append(target)
    summary=[]
    def comparison(filename,title,case,observables,alternate,tracking=False,axis="s [m]",span="0:48",ticks=None):
        cpp,lua=figures/f'{case}-cpp.tsv',figures/f'{case}-lua.tsv'
        commands=[f'set multiplot layout 4,2 rowsfirst title {quoted(title)} font ",12" margins 0.13,0.97,0.07,0.92 spacing 0.12,0.055']
        if ticks:commands.append('set xtics '+ticks)
        for obs,label in observables:
            rows=selected(cases[case]['cpp'],obs)
            error=max(abs(r[3]-r[2]) for r in rows)
            alt=[abs(r[4]-(r[3] if tracking else r[2])) for r in rows if math.isfinite(r[4])]
            upper=10**math.ceil(math.log10(max([error,1e-15]+alt)*2))
            summary.append(dict(case=case,observable=obs,reference_remainder=error,
                                alternative_difference=max(alt) if alt else None,
                                native_minus_alternative=max((abs(r[3]-r[4]) for r in rows if math.isfinite(r[4])),default=None)))
            cond=f'($1=={obs}?$2:1/0)'
            commands+=['unset logscale',f'set xrange [{span}]','set yrange [*:*]',
                       'set format y "%g"','set xlabel '+quoted(axis),'set ylabel '+quoted(label),
                       'set title "Values"','set key top right']
            curves=[f'{quoted(cpp)} using {cond}:3 with lines ls 1 title "Analytic reference"',
                    f'{quoted(cpp)} using {cond}:4 with points ls 2 title "Native C++"']
            if alternate:curves.append(f'{quoted(cpp)} using {cond}:5 with '+('points' if tracking else 'lines')+f' ls 4 title {quoted(alternate)}')
            commands+=['plot '+', \\\n'.join(curves),'set logscale y',f'set yrange [1e-16:{upper:.17g}]',
                       'set format y "10^{%L}"','set ylabel "Absolute difference"','set title "Residuals and remainders"']
            curves=[f'{quoted(cpp)} using {cond}:(err($4-$3)) with lines ls 2 title "C++ - reference"',
                    f'{quoted(lua)} using {cond}:(err($4-$3)) with lines ls 3 title "Lua - reference"']
            if alternate:curves.append(f'{quoted(cpp)} using {cond}:(err($5-'+('$4' if tracking else '$3')+')) with '+('points' if tracking else 'lines')+f' ls 4 title {quoted("Tracking - OTM" if tracking else alternate+" - reference")}')
            commands+=['plot '+', \\\n'.join(curves)]
        render(filename,commands)
    labels=['Re f_{10011}','Im f_{10011}','Re f_{10101}','Im f_{10101}']
    comparison('09-zero-chromatic','Chromatic coupling at exactly zero geometric coupling',
               'chromatic-coupling',list(enumerate(labels,1)),'Off-energy FD')
    comparison('10-chromatic-coupling','B77 full chromatic coupling: direct and F terms, J=0.002 /m',
               'chromatic-coupling',list(enumerate(labels,5)),'Direct B71 only')
    comparison('11-focusing','Focusing RDTs: first-order lattice sum, exact OTM, actual tracking harmonics',
               'focusing',list(enumerate(['Re f_{2000}','Im f_{2000}','Re f_{0020}','Im f_{0020}'],1)),
               'Tracking harmonics',True)
    commands=['set multiplot layout 3,2 rowsfirst title "Thick hardware: distributed integrals and integration-order remainders" font ",12" margins 0.14,0.97,0.08,0.92 spacing 0.14,0.08']
    thick=figures/'sextupole-thick-cpp.tsv';bend=figures/'bends-cpp.tsv';scan=figures/'otm-scan-cpp.tsv'
    for obs,label in enumerate(['Chromaticity, maximum absolute error','D^{(2)}, maximum absolute error [m]','Chromatic coupling, maximum absolute error'],1):
        commands+=['set logscale xy','set xrange [0.04:0.5]','set yrange [1e-16:*]',
                   'set xtics ("0.05" 0.05,"0.1" 0.1,"0.2" 0.2,"0.4" 0.4)',
                   'set format y "10^{%L}"','set xlabel "Sextupole length [m]"','set ylabel '+quoted(label),
                   'set title "Native - distributed analytic integral"','set key top left',
                   f'plot {quoted(thick)} using ($1=={obs}?$2:1/0):(err($4)) with linespoints ls 2 title "method 2", {quoted(thick)} using ($1=={obs}?$2:1/0):(err($5)) with linespoints ls 4 title "method 4"']
        if obs<3:
            first=1 if obs==1 else 3
            commands+=['set xrange [0.25:1.4]','set yrange [1e-10:*]',
                       'set xtics ("0.3" 0.3,"0.6" 0.6,"1.2" 1.2)',
                       'set xlabel "Combined bend length [m]"','set ylabel "Maximum linear-map / dispersion remainder"',
                       f'set title "h=0.04 /m, k1={0.02 if obs==1 else -0.02} /m^2"',
                       f'plot {quoted(bend)} using ($1=={first}?$2:1/0):(err($4)) with linespoints ls 2 title "method 2: local order 3", {quoted(bend)} using ($1=={first+1}?$2:1/0):(err($4)) with linespoints ls 4 title "method 4: local order 5"']
        else:
            commands+=['set xrange [0.0002:0.0012]','set yrange [1e-6:*]',
                       'set xtics ("0.00025" 0.00025,"0.0005" 0.0005,"0.001" 0.001)',
                       'set xlabel "Quadrupole strength error [1/m]"','set ylabel "Maximum focusing RDT remainder"',
                       'set title "C87 spatial mean: first-order bias"',
                       f'plot {quoted(scan)} using 2:4 with linespoints ls 2 title "Direct OTM", {quoted(scan)} using 2:5 with linespoints ls 4 title "After mean subtraction"']
    render('12-thick-hardware',commands)
    comparison('13-otm-mean','C87 spatial subtraction: a counterexample with one quadrupole error',
               'otm-mean',list(enumerate(['Re f_{2000}','Im f_{2000}','Re f_{0020}','Im f_{0020}'],1)),
               'After mean subtraction')

    api=figures/'gnf-api-cpp.tsv';apilua=figures/'gnf-api-lua.tsv'
    commands=['set multiplot layout 3,2 rowsfirst title "Public normal():analyse(): chromatic and geometric generators" font ",12" margins 0.14,0.97,0.08,0.92 spacing 0.13,0.08']
    for obs,label in enumerate(['|f_{10011}|','|f_{10101}|','|f_{3000}|'],1):
        cond=f'($1=={obs}?$2:1/0)'
        commands+=['unset logscale','set xrange [0.7:4.3]','set yrange [*:*]','set xtics 1',
                   'set format y "%g"','set xlabel "Lattice case"','set ylabel '+quoted(label),
                   'set title "Native Twiss input to the paper lattice sum"','set key top left',
                   f'plot {quoted(api)} using {cond}:3 with lines ls 1 title "Paper reference", {quoted(api)} using {cond}:4 with points ls 2 title "Native gnfu"',
                   'set logscale y','set yrange [1e-16:1e-10]','set format y "10^{%L}"',
                   'set ylabel "Complex absolute difference"','set title "gnfu - reference, including phase"',
                   f'plot {quoted(api)} using {cond}:(err($5)) with linespoints ls 2 title "C++", {quoted(apilua)} using {cond}:(err($5)) with linespoints ls 3 title "Lua"']
        for kind in [obs,obs+3]:
            rows=selected(cases['gnf-api']['cpp'],kind)
            summary.append(dict(case='gnf-api',observable=kind,complex_error=max(r[4] for r in rows)))
    render('14-native-generators',commands)
    comparison('15-second-order','B78: mixed normal/skew error coefficient; first-order conventions fixed',
               'second-order',list(enumerate(['Re f_{1001}^{(2)}','Im f_{1001}^{(2)}','Re f_{1010}^{(2)}','Im f_{1010}^{(2)}'],1)),
               'Literal B78 (+ brackets)',axis='Case (9-16: chromatic control)',span='0.7:16.3')
    comparison('16-distributed-fit','Twelve distributed errors: reconstruction and linearized noise prediction',
               'distributed-fit',list(enumerate(['Normal error, noise-free [1/m]','Skew error, noise-free [1/m]',
                                                'Normal error, normalized noise 10^{-6} [1/m]','Skew error, normalized noise 10^{-6} [1/m]'],1)),
               'Truth + SVD noise prediction',axis='Cell',span='0.7:6.3')

    comparison('17-chromatic-brackets','B80-B88: nonlinear chromatic generator and tune-denominator derivative',
               'chromatic-brackets',list(enumerate(['Re f_{10011}^{(2)}','Im f_{10011}^{(2)}','Re f_{10101}^{(2)}','Im f_{10101}^{(2)}'],1)),
               'Literal B78 (+ brackets)',axis='Case: 3+1, 1+3, tune slope',span='0.7:12.3')
    gain=figures/'calibration-cpp.tsv';spectrum=figures/'calibration-svd-cpp.tsv'
    commands=['set multiplot layout 2,2 rowsfirst title "BPM/corrector gain calibration: explicit gauge and one Twiss" font ",12" margins 0.14,0.97,0.09,0.91 spacing 0.14,0.12',
              'unset logscale','set xrange [0.5:12.5]','set yrange [*:*]','set xtics 2','set format y "%g"',
              'set xlabel "BPM coordinate index (x,y alternating)"','set ylabel "Relative gain error"','set title "Twelve BPM coordinate gains"','set key top right',
              f'plot {quoted(gain)} using ($1==1?$2:1/0):3 with lines ls 1 title "Injected", {quoted(gain)} using ($1==1?$2:1/0):4 with points ls 2 title "Native match"',
              'set logscale y','set yrange [1e-16:1e-9]','set format y "10^{%L}"','set ylabel "Absolute reconstruction error"','set title "Noise-free gain recovery"',
              f'plot {quoted(gain)} using ($1==1?$2:1/0):(err($4-$3)) with linespoints ls 2 title "BPM gains"',
              'set xrange [0.5:14.5]','set yrange [1e-17:10]','set xlabel "Singular-value index"','set ylabel "Singular value"','set title "Global gain gauge: one singular value vanishes"',
              f'plot {quoted(spectrum)} using 2:(err($4)) with linespoints ls 3 title "Both correctors free", {quoted(spectrum)} using 2:(err($5)) with linespoints ls 2 title "Horizontal gain fixed"',
              'unset logscale','set xrange [0.5:1.5]','set yrange [-0.0002:0.0025]','set xtics ("Vertical corrector" 1)','set format y "%g"','set xlabel ""','set ylabel "Relative gain error"','set title "Horizontal corrector gain defines the scale"',
              f'plot {quoted(gain)} using ($1==2?$2:1/0):3 with points pt 6 ps 2 lc rgb "#222222" title "Injected", {quoted(gain)} using ($1==2?$2:1/0):4 with points ls 2 title "Native match"']
    render('18-calibration',commands)

    comparison('19-chromatic-basis','B77 to full generator: independent frame conversion at the closed orbit',
               'chromatic-basis',list(enumerate(labels,1)),'Unconverted B77',
               axis='Lattice/sign case',span='0.7:8.3')
    canonical=figures/'canonical-tracking-cpp.tsv';canonical_lua=figures/'canonical-tracking-lua.tsv'
    commands=['set multiplot layout 2,1 title "Native 6D tracking: canonical structure and reversibility" font ",12" margins 0.14,0.97,0.10,0.91 spacing 0.10,0.12',
              'set logscale y','set yrange [1e-17:1e-10]','set xrange [0.7:10.3]',
              'set xtics 1','set format y "10^{%L}"','set xlabel "Cases 1-5: method 2; cases 6-10: method 4"']
    for obs,label in [(1,'Poisson brackets through degree 3'),(2,'Forward/backward identity through degree 4')]:
        commands+=['set title '+quoted(label),'set ylabel "Maximum weighted coefficient residual"',
                   f'plot {quoted(canonical)} using ($1=={obs}?$2:1/0):(err($4)) with linespoints ls 2 title "C++", {quoted(canonical_lua)} using ($1=={obs}?$2:1/0):(err($4)) with linespoints ls 3 title "Lua"']
        summary.append(dict(case='canonical-tracking',observable=obs,max_residual=max(r[3] for r in selected(cases['canonical-tracking']['cpp'],obs))))
    render('20-canonical-tracking',commands)
    if args.lhc:
        ticks='("method 2" 1,"method 4" 2)'
        comparison('21-lhc-basis-api','LHC: common-frame API bridge (native lower-order inputs)',
                   'lhc-basis-api',list(enumerate(labels,1)),'Unconverted linear RDT',
                   axis='Integration method of the native lattice',span='0.7:2.3',ticks=ticks)
        comparison('22-lhc-b77-models','LHC B77: native physics versus the paper, and versus the paper plus native terms',
                   'lhc-basis-paper',list(enumerate(labels,1)),'Paper plus native bends and orbit',
                   axis='Integration method of the native lattice',span='0.7:2.3',ticks=ticks)
        comparison('23-lhc-generator','LHC: full-generator prediction with the native bend and orbit terms',
                   'lhc-basis-generator',list(enumerate(labels,1)),'Paper prediction alone',
                   axis='Integration method of the native lattice',span='0.7:2.3',ticks=ticks)

    joint=figures/'joint-calibration-cpp.tsv';joint_lua=figures/'joint-calibration-lua.tsv'
    commands=['set multiplot layout 2,2 rowsfirst title "Joint magnetic/instrument fit: 48 observations, 36 anchored parameters" font ",12" margins 0.13,0.97,0.10,0.91 spacing 0.13,0.12',
              'unset logscale','set xrange [0.5:36.5]','set yrange [*:*]','set xtics 5','set format y "%g"',
              'set xlabel "Parameter index (units defined in findings)"','set ylabel "Parameter value"',
              'set title "Noise-free: four native parametric Twiss calls"',
              f'plot {quoted(joint)} using ($1==1?$2:1/0):3 with lines ls 1 title "Injected", {quoted(joint)} using ($1==1?$2:1/0):4 with points ls 2 title "Native match"',
              'set logscale y','set yrange [1e-16:1e-9]','set format y "10^{%L}"','set ylabel "Absolute parameter error"','set title "Noise-free recovery"',
              f'plot {quoted(joint)} using ($1==1?$2:1/0):(err($4-$3)) with linespoints ls 2 title "C++", {quoted(joint_lua)} using ($1==1?$2:1/0):(err($4-$3)) with lines ls 3 title "Lua"',
              'unset logscale','set yrange [*:*]','set format y "%g"','set ylabel "Parameter shift"','set title "Weighted noise 10^{-6}: five Twiss calls"',
              f'plot {quoted(joint)} using ($1==2?$2:1/0):($5-$3) with lines ls 1 title "SVD projection", {quoted(joint)} using ($1==2?$2:1/0):($4-$3) with points ls 2 title "Native match"',
              'set logscale y','set yrange [1e-16:1e-8]','set format y "10^{%L}"','set ylabel "Absolute difference from linear prediction"','set title "Noise response beyond first order"',
              f'plot {quoted(joint)} using ($1==2?$2:1/0):(err($4-$5)) with linespoints ls 2 title "C++", {quoted(joint_lua)} using ($1==2?$2:1/0):(err($4-$5)) with lines ls 3 title "Lua"']
    render('24-joint-calibration',commands)
    for obs in [1,2]:
        rows=selected(cases['joint-calibration']['cpp'],obs)
        summary.append(dict(case='joint-calibration',observable=obs,max_prediction_error=max(abs(r[3]-r[4]) for r in rows)))

    for case,title in [('distributed-generators','Distributed thick generators'),('overlapping-sources','Coincident / partially overlapping source integrals')]:
        source=figures/(case+'-cpp.tsv');lua=figures/(case+'-lua.tsv')
        yrange='[1e-16:1e-8]' if case=='overlapping-sources' else '[1e-7:*]' # overlapping: exact map, roundoff
        commands=['set multiplot layout 2,1 title '+quoted(title)+' font ",12" margins 0.14,0.97,0.10,0.91 spacing 0.10,0.12',
                  'set logscale xy','set xrange [0.8:5]','set yrange '+yrange,'set xtics ("1" 1,"2" 2,"4" 4)',
                  'set format y "10^{%L}"','set xlabel "nslice (convergence check at fixed physical model)"',
                  'set ylabel "Maximum absolute coefficient remainder"']
        for lattice in [1,2]:
            obs=2*lattice-1
            commands+=['set title '+quoted('Reference configuration '+str(lattice)),
                f'plot {quoted(source)} using ($1=={obs}?$2:1/0):4 with linespoints ls 2 title "method 2", {quoted(source)} using ($1=={obs+1}?$2:1/0):4 with linespoints ls 4 title "method 4", {quoted(lua)} using ($1=={obs+1}?$2:1/0):4 with lines ls 3 title "method 4 Lua"']
        render('25-'+case,commands)
    probes=figures/'orm-probes-cpp.tsv'
    commands=['set multiplot layout 2,2 title "Finite corrector probes: sextupole feed-down cancellation (A48-A52)" font ",12" margins 0.13,0.97,0.10,0.91 spacing 0.13,0.12',
              'set logscale xy','set xrange [4e-5:2.5e-4]','set yrange [1e-7:1]','set format y "10^{%L}"',
              'set xlabel "Corrector step [rad]"','set ylabel "Maximum absolute ORM remainder"']
    for i in range(4):
        commands+=['set title '+quoted('Lattice '+str(i//2+1)+', '+('horizontal' if i%2==0 else 'vertical')+' corrector'),
            f'plot {quoted(probes)} using ($1=={2*i+1}?$2:1/0):4 with linespoints ls 2 title "One-sided: order 1", {quoted(probes)} using ($1=={2*i+2}?$2:1/0):4 with linespoints ls 4 title "Symmetric: order 2"']
    render('26-orm-probes',commands)
    inverse=figures/'offenergy-fit-cpp.tsv';counts=figures/'offenergy-counts-cpp.tsv';curved=figures/'curvature-domain-cpp.tsv'
    commands=['set multiplot layout 2,2 title "Complete-paper applications: off-energy inversion and curved-model boundary" font ",12" margins 0.13,0.97,0.10,0.91 spacing 0.13,0.12',
              'unset logscale','set xrange [0.7:4.3]','set yrange [*:*]','set xtics ("K2 sf0" 1,"K2 sd3" 2,"J2 sf0" 3,"J2 sd3" 4)',
              'set xlabel "Sextupole error parameter"','set ylabel "Integrated strength [1/m^2]"','set title "Four errors; three observable systems"',
              f'plot {quoted(inverse)} using ($1==1?$2:1/0):3 with lines ls 1 title "Injected", '+', '.join(f'{quoted(inverse)} using ($1=={i}?$2:1/0):4 with points pt {i+4} ps 0.7 title {quoted(label)}' for i,label in enumerate(['Off-energy ORM + D','Chromatic beta + RDT + D2','Chromatic phase + RDT + D2'],1)),
              'set logscale y','set yrange [1e-16:1e-8]','set format y "10^{%L}"','set ylabel "Absolute reconstruction error"','set title "Native inverse closure; rank checked separately"',
              'plot '+', '.join(f'{quoted(inverse)} using ($1=={i}?$2:1/0):(err($4-$3)) with linespoints pt {i+4} title {quoted(label)}' for i,label in enumerate(['Off-energy','Beta system','Phase system'],1)),
              'unset logscale','set xrange [0.7:3.3]','set yrange [0:4]','set format y "%g"','set xtics ("Off-energy" 1,"Beta" 2,"Phase" 3)',
              'set xlabel "One command batches both energies for ORM"','set ylabel "Twiss commands in the fit"','set title "Targets require two additional batched commands"',
              f'plot {quoted(counts)} using ($1==1?$2:1/0):4 with points pt 7 ps 1.2 lc rgb "#1261a0" title "Native match"',
              'set logscale y','set xrange [0.7:16.3]','set yrange [1e-16:1e-10]','set xtics 4','set format y "10^{%L}"',
              'set xlabel "Sector case: energy, curvature sign, length, method"','set ylabel "Maximum coefficient difference"',
              'set title "Full canonical Hamiltonian vs native sector body"',
              f'plot {quoted(curved)} using 2:(err($4)) with linespoints ls 2 title "Six coordinates, through degree 4"']
    render('27-offenergy-and-domain',commands)

    from reportlab.lib import colors,pagesizes
    from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
    from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,LongTable,TableStyle
    from pypdf import PdfReader,PdfWriter
    styles=getSampleStyleSheet();styles['Heading1'].keepWithNext=True;styles['Heading2'].keepWithNext=True;styles.add(ParagraphStyle(name='EvidenceBody',fontSize=9,leading=12,spaceAfter=6))
    def inline(s):
        return re.sub(r'`([^`]+)`',lambda m:'<font face="Courier">'+m[1]+'</font>',html.escape(s))
    flow=[]
    certificate=out/'verification.json'
    if certificate.exists():
        record=json.loads(certificate.read_text())
        if not record.get('verified') or record['binary_sha256']!=provenance['binary_sha256']:
            raise ValueError('verification certificate does not match the exported data')
        for name,digest in record['log_sha256'].items():
            if hashlib.sha256((out/name).read_bytes()).hexdigest()!=digest:
                raise ValueError('verified log changed: '+name)
        for directory,metadata in [(out/'data',json.loads((out/'data-provenance.json').read_text())),(data,provenance)]:
            for name,digest in metadata['data_sha256'].items():
                if hashlib.sha256((directory/name).read_bytes()).hexdigest()!=digest:
                    raise ValueError('verified data changed: '+name)
        flow.append(Paragraph('Verification record',styles['Heading1']))
        flow.append(Paragraph('Four fresh processes; source and binary stability checked during execution. '
            'The recorded numerical sources can differ from later documentation or renderer edits.',styles['EvidenceBody']))
        rows=[['Engine / JIT','Comparisons','Twiss','Track']]
        for run in record['runs']:
            total=run['totals'];rows.append([run['engine']+' / '+run['jit'],total['checks'],total['twiss'],total['track']])
        table=LongTable(rows,colWidths=[185,115,110,110],repeatRows=1)
        table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dce7f0')),('BOTTOMPADDING',(0,0),(-1,-1),8)]))
        flow.append(table);flow.append(Spacer(1,10))
        for label,value in [('UTC',record['utc']),('Binary SHA-256',record['binary_sha256']),
                            ('Certificate SHA-256',hashlib.sha256(certificate.read_bytes()).hexdigest())]:
            flow.append(Paragraph(inline(label+': '+value),styles['EvidenceBody']))
        flow.append(Paragraph('Negative controls: '+str(len(record['sensitivity']))+
            ' intended failures accepted. Native export bit parity: '+str(record['export_bit_parity_checked'])+
            ('. LHC parity (JIT on and off separately): '+str(record.get('lhc_native_bit_parity',False)) if args.lhc else '')+'.',styles['EvidenceBody']))
        from reportlab.platypus import PageBreak
        flow.append(PageBreak())
    findings_text=(root/'findings.md').read_text()
    if not args.lhc:
        findings_text=re.sub(r'## Frozen LHC reference and model boundary\n.*?(?=## Verification strength)', '',findings_text,flags=re.S)
        findings_text=re.sub(r'On the full LHC this term.*?asserted there\.',
            'This report validates the simple reference machine and isolated canonical controls. Real-machine applications are deferred.',findings_text,flags=re.S)
        findings_text=findings_text.replace('the optional\nLHC case adds 144. ', '')
        findings_text=findings_text.replace(';\nthe audited LHC native values do so with JIT on and off separately', '')
        findings_text=findings_text.replace('synthetic and frozen LHC references provide the accepted figure substitutes', 'synthetic reference lattices provide the figure substitutes used here')
    lines=findings_text.splitlines();i=0
    while i<len(lines):
        line=lines[i]
        if line.startswith('|'):
            table=[]
            while i<len(lines) and lines[i].startswith('|'):
                row=[v.strip() for v in lines[i].strip('|').split('|')]
                if not all(re.fullmatch(r'[-: ]+',v) for v in row):table.append([Paragraph(inline(v),styles['EvidenceBody']) for v in row])
                i+=1
            width=[65,175,285] if len(table[0])==3 else [75,450]
            t=LongTable(table,colWidths=width,repeatRows=1)
            t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dce7f0')),
                                   ('VALIGN',(0,0),(-1,-1),'TOP'),('BOTTOMPADDING',(0,0),(-1,-1),6),
                                   ('LINEBELOW',(0,0),(-1,0),0.5,colors.HexColor('#16324f'))]))
            flow+=[t,Spacer(1,8)];continue
        if line.startswith('#'):
            level=len(line)-len(line.lstrip('#'))
            flow.append(Paragraph(inline(line.lstrip('# ')),styles['Title' if level==1 else 'Heading2']));i+=1;continue
        if not line.strip():i+=1;continue
        paragraph=[]
        while i<len(lines) and lines[i].strip() and not lines[i].startswith(('#','|')):
            paragraph.append(lines[i]);i+=1
        flow.append(Paragraph(inline(' '.join(paragraph)),styles['EvidenceBody']))
    flow.append(Paragraph('Reading the new figures',styles['Heading2']))
    figure_notes=('9: exact zero-geometric chromatic coupling; the previously erased derivatives are nonzero. '
        '10: full B77 versus direct B71 only; the residual of the full formula is a finite-skew truncation remainder. '
        '11: the tracking harmonics agree with exact OTM extraction, while C61 is first order. '
        '12: method 2 uses midpoint sextupole quadrature; method 4 integrates the cubic response exactly in this hard-edge model. '
        'Combined-bend local remainders have orders 3 and 5. '
        '13: C87 spatial subtraction introduces a bias on the same single-error channel. '
        '14: native gnfu/haml are compared with thin-source lattice sums using native Twiss optics. '
        '15: the two B78 correction brackets need minus signs in the first-order convention checked here. '
        'Cases 1-8 use native lattice elements; 9-16 use public canonical exppb maps with a pt-dependent skew Hamiltonian. '
        '16: six normal and six skew errors are reconstructed with and without deterministic synthetic noise. '
        '17: all degree pairs contributing to linear chromatic focusing/coupling are checked through native exppb and normal, including tune-denominator derivatives. '
        '18: the BPM/corrector gain gauge is exhibited by native SVD and fixed before fitting. '
        '19: independent B77-to-generator prediction in four thin lattices, both skew signs. '
        '20: six-coordinate Poisson brackets and native forward/backward tracking; five cases include thick magnets, a TPSA knob, combined fields and dipole faces/fringes. '
        '21: LHC API consistency after a common-frame conversion, using native lower-order inputs. '
        '22: the paper B77 differs from the native LHC by 3.42e-6 (f1001); the native bend body, bend edges and kinetic coupling of the nominal closed orbit, derived from the exact Hamiltonians, account for it to 3e-11. '
        '23: the full generator is predicted by the paper sources plus the same native terms. '
        '24: joint magnetic and instrument reconstruction; indices 1-6 are normal and 7-12 skew integrated quadrupole errors [1/m], 13-24 BPM gains, 25-30 BPM rolls [rad], 31-32 corrector gains, and 33-36 corrector rolls [rad]. One corrector gain per plane is fixed; heterogeneous weights and inverse-weight noise are used. '
        '25: distributed generators converge at the stated integration orders; overlapping source integrals are exact to roundoff at every nslice (exact quadrupole map with dipole terms); nslice is used solely to verify convergence. '
        '26: symmetric corrector probes cancel the first-order sextupole bias. '
        '27: off-energy ORM/dispersion and chromatic beta/phase systems reconstruct four sextupole errors; the curved-sector control uses the full canonical Hamiltonian. '
        'Data remain unfiltered; a 10^-16 display floor is used only for logarithmic plots.')
    if not args.lhc:figure_notes=re.sub(r'21: LHC.*?(?=24: joint)', '',figure_notes)
    flow.append(Paragraph(figure_notes,styles['EvidenceBody']))
    inventory=json.loads((root/'equations.json').read_text())
    from reportlab.platypus import PageBreak
    flow.append(PageBreak());flow.append(Paragraph('Numbered-equation inventory',styles['Heading1']))
    flow.append(Paragraph(inline(inventory['scope']),styles['EvidenceBody']))
    flow.append(Paragraph('299 numbered equations: text 1-53, A1-A52, B1-B101, C1-C93. '
        'The machine-readable equations.json assigns each ID; the verifier rejects missing IDs or unknown blocks. '
        'The table groups intermediate derivation lines with their defining or final observable.',styles['EvidenceBody']))
    rows=[[Paragraph(v,styles['EvidenceBody']) for v in ['Equations','Executable blocks','Validation route']]]
    for group in inventory['groups']:
        prefix=group['prefix'];label=prefix+str(group['first'])+'-'+prefix+str(group['last'])
        blocks=[name for name in group['blocks'] if args.lhc or name!='lhc-chromatic-basis']
        reference=group['reference']
        if not args.lhc:reference=reference.split('; LHC')[0]+'.' if '; LHC' in reference else reference
        rows.append([Paragraph(inline(v),styles['EvidenceBody']) for v in [label,', '.join(blocks),reference]])
    table=LongTable(rows,colWidths=[60,175,290],repeatRows=1)
    table.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dce7f0')),('VALIGN',(0,0),(-1,-1),'TOP'),('BOTTOMPADDING',(0,0),(-1,-1),7)]))
    flow.append(table)
    findings=out/'equation-findings.pdf'
    SimpleDocTemplate(str(findings),pagesize=pagesizes.A4,leftMargin=35,rightMargin=35,topMargin=35,bottomMargin=35).build(flow)
    reader=PdfReader(base);writer=PdfWriter();writer.add_page(reader.pages[0]);writer.append(findings)
    for page in reader.pages[1:-1]:writer.add_page(page)
    for page in pages:writer.append(page)
    writer.add_page(reader.pages[-1])
    target=out/'franchi-2023-evidence.pdf'
    with target.open('wb') as file:writer.write(file)
    manifest={'data_provenance':provenance,'native_lua_cpp_bit_identical':True,'summary':summary,'suite_sha256':hashes(p for p in root.iterdir() if p.is_file()),
              'base_manifest_sha256':hashlib.sha256((out/'manifest.json').read_bytes()).hexdigest(),
              'output_sha256':hashlib.sha256(target.read_bytes()).hexdigest()}
    (out/'extended-manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(target)
    print('PAGES',len(PdfReader(target).pages))
    for row in summary:print(row)


if __name__=='__main__':main()
