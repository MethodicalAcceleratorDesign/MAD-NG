#!/usr/bin/env python3
"""Assemble verified Franchi, LHC and Lie evidence without rerunning physics."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import shutil
from reportlab.lib import colors,pagesizes
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,PageBreak
from pypdf import PdfReader,PdfWriter

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--franchi',type=Path,required=True)
parser.add_argument('--lie',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
a=parser.parse_args();franchi=a.franchi.resolve();lie=a.lie.resolve();out=a.output.resolve()
out.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
main=json.loads((franchi/'verification.json').read_text());aux=json.loads((lie/'verification.json').read_text())
assert main['verified'] and main['lhc'] and main['lhc_native_bit_parity'] and aux['verified']
assert main['binary_sha256']==aux['binary_sha256']
for name,value in main['log_sha256'].items():assert sha(franchi/name)==value
for run in aux['runs']:assert sha(lie/run['log'])==run['log_sha256']
lines=[line.split('\t') for line in (franchi/'cpp-jit-on.log').read_text().splitlines()]
bodies=[r for r in lines if r[0]=='LHC_BODY'];cell=[r for r in lines if r[0]=='LHC_CELL']
assert len(bodies)==6 and len(cell)==2
rows=[]
for i,r in enumerate(bodies,1):rows.append((i,float(r[3]),r[1]+' M'+r[2]))
for r in cell:
 rows.append((len(rows)+1,float(r[3]),'Cellule PB M'+r[1]))
 rows.append((len(rows)+1,float(r[4]),'Cellule inverse M'+r[1]))
(out/'lhc-residuals.tsv').write_text(''.join(f'{i}\t{err:.17g}\t"{label}"\n' for i,err,label in rows))
gp=f'''set terminal pdfcairo color size 8.27in,5.3in font 'Helvetica,10'
set output '{out}/lhc-residuals.pdf'
set datafile separator '\\t'
set title 'LHC : controles de cartes aux echelles physiques fixes'
set ylabel 'Residus normalises (maximum des coefficients ponderes)'
set logscale y
set yrange [1e-20:1e-10]
set grid ytics
set xtics out nomirror rotate by -40 left offset 0,-0.5 font ',8'
set bmargin 10
set boxwidth 0.6
set style fill solid 0.65
plot '{out}/lhc-residuals.tsv' using 1:2:xtic(3) with boxes lc rgb '#1261a0' notitle, 2e-11 with lines dt 2 lc rgb '#bc532a' title 'Tolerance'
unset output
'''
(out/'lhc-residuals.gp').write_text(gp)
subprocess.run([shutil.which('gnuplot') or '/usr/local/bin/gnuplot',str(out/'lhc-residuals.gp')],check=True)
styles=getSampleStyleSheet();styles.add(ParagraphStyle(name='BodyFR',fontSize=10,leading=13,spaceAfter=8))
flow=[]
def para(s,style='BodyFR'):flow.append(Paragraph(s,styles[style]))
def table(headers,rows):
 t=Table([[Paragraph(str(x),styles['BodyFR']) for x in r] for r in [headers]+rows],colWidths=[170,350],repeatRows=1)
 t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dce7f0')),('VALIGN',(0,0),(-1,-1),'TOP'),('BOTTOMPADDING',(0,0),(-1,-1),7)]));flow.extend([t,Spacer(1,8)])
para('MAD-NG : benchmark physique final','Title')
para('Papier de Franchi, LHC et slides ATS 19-26','Heading2')
counts=[r['totals']['checks'] for r in main['runs']];assert len(set(counts))==1
para(f'<b>Validation finale :</b> {counts[0]:,} comparaisons Franchi/LHC dans chacun des quatre processus Lua/C++, JIT actif/inactif, puis 146 diagnostics Lie par processus. Les 299 equations numerotees sont toutes rattachees a un controle executable. Les definitions et etapes intermediaires peuvent etre couvertes par une identite equivalente ; ce ne sont pas 299 transcriptions independantes.')
para(f"Instantane de production : <b>{main['binary_source_manifest']['commit'][:8]}</b>. Binaire prive, sources et lattice figees par SHA-256. Aucun changement de production ajoute pour cette extension LHC/Lie.")
table(['Couverture','Resultat et portee'],[
 ['Reference simple','36 blocs, 6 279 comparaisons. Predictions analytiques, integrales, API natives, fits et controles canoniques. Les entrees ESRF/EBS originales ne sont pas disponibles.'],
 ['LHC complet','84 comparaisons supplementaires. Methodes 2/4, modele physique original et controle magnetique du papier. Le reste B77 du modele complet reste visible.'],
 ['Corps et cellule LHC','80 comparaisons supplementaires. MB, MQ et MS reels ; cellule de 106.897 m avec les franges originales et un knob sextupolaire.'],
 ['Controles de sensibilite','Neuf fautes volontaires rejetees par leur assertion prevue dans chacun des deux moteurs. Les exports natifs ainsi que les coefficients de cellule concordent au bit pres entre Lua et C++ pour chaque reglage JIT.'],
 ['Operateur de Lie','Integration discrete et troncature sont distinguees. Une limitation connue a champ constant non lineaire est reproduite puis converge avec les ordres de garde ; PASS ne certifie pas le resultat a faible ordre.']])
para('Ce que le resultat ne permet pas de conclure','Heading2')
para('La symplecticite et la reversibilite ne prouvent pas seules la justesse physique des franges. Les corps sans franges disposent de references Hamiltoniennes independantes ; la cellule complete controle leur assemblage canonique. Le modele LHC complet contient des termes cinetiques courbes absents du Hamiltonien magnetique du papier. Le controle sectoriel prouve ce mecanisme, sans attribuer numeriquement tout le reste LHC a un seul terme.')
flow.append(PageBreak())
para('LHC : elements, cellule et residus','Title')
para('Les forces proviennent de la lattice B1 fournie et figee, a 6.8 TeV. La cellule va de l\'entree de MQ.12R2.B1 a l\'entree de MQ.14R2.B1. Ses aimants et franges sont conserves ; MS.13R2.B1 recoit un knob relatif de controle.')
table(['Controle','Construction'],[
 ['MB.A13R2.B1','L=14.3 m. Hamiltonien canonique courbe complet ; franges desactivees uniquement pour cette comparaison du corps.'],
 ['MQ.12R2.B1','L=3.1 m. Flot quadrupolaire paraxial exact et reste cinetique, selon la meme composition que le tracking. Knob relatif k1, po=2.'],
 ['MS.13R2.B1','L=0.369 m. Hamiltonien de derive exacte et potentiel sextupolaire, avec knob relatif k2, po=2.'],
 ['Cellule avec franges','15 crochets de Poisson 6D au degre trois ; aller-retour des six sorties au degre quatre. Methodes 2/4.'],
 ['Echelles fixes','x,y=1 mm ; px,py=0.1 mrad ; t=1 cm ; pt=1e-5 ; knob=1e-3. Coefficient de map multiplie par les echelles du monome, divise par celle de sa sortie. Crochet multiplie par 1e-7/(echelle_i*echelle_j).']])
table(['Mesure','Maximum sur methodes 2/4'],[
 ['Corps / composition de Lie',f'{max(float(r[3]) for r in bodies):.6e}'],
 ['Cellule : crochets 6D',f'{max(float(r[3]) for r in cell):.6e}'],
 ['Cellule : aller-retour',f'{max(float(r[4]) for r in cell):.6e}'],
 ['Coefficients natifs compares',str(main['lhc_cell_coefficients'])+' par processus, methodes 2 et 4 reunies']])
para('La figure suivante affiche ces residus ponderes. Les pages suivantes rassemblent les controles equation par equation, leurs domaines de validite, puis les diagnostics detailles des slides ATS. Les scripts, fichiers numeriques, journaux et certificats accompagnent ce rapport.')
notes=out/'final-overview.pdf';SimpleDocTemplate(str(notes),pagesize=pagesizes.A4,leftMargin=38,rightMargin=38,topMargin=35,bottomMargin=35).build(flow)
parts=[notes,out/'lhc-residuals.pdf',franchi/'franchi-2023-evidence.pdf',lie/'report'/'lie-tracking-audit.pdf']
writer=PdfWriter()
for p in parts:writer.append(p)
final=out/'madng-physics-final.pdf'
with final.open('wb') as f:writer.write(f)
manifest={'franchi_verification_sha256':sha(franchi/'verification.json'),'lie_verification_sha256':sha(lie/'verification.json'),'script_sha256':sha(Path(__file__)),'parts_sha256':{str(p):sha(p) for p in parts},'pdf_sha256':sha(final)}
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(final);print('PAGES',len(PdfReader(final).pages))
