"""Render the verified Lie/tracking diagnostics without rerunning physics."""
import argparse
from pathlib import Path
import hashlib
import json
import math
import subprocess
from reportlab.lib import colors,pagesizes
from reportlab.lib.styles import getSampleStyleSheet,ParagraphStyle
from reportlab.platypus import SimpleDocTemplate,Paragraph,Spacer,Table,TableStyle,PageBreak
from pypdf import PdfReader,PdfWriter

root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--evidence',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
evidence=args.evidence.resolve();certificate=json.loads((evidence/'verification.json').read_text())
assert certificate['verified'] and certificate['diagnostic_lua_cpp_bit_parity']
assert hashlib.sha256((root/'check-lie.mad').read_bytes()).hexdigest()==certificate['script_sha256']
for run in certificate['runs']:
 assert hashlib.sha256((evidence/run['log']).read_bytes()).hexdigest()==run['log_sha256']
rows=[line.split('\t') for line in (evidence/'cpp-jit-on.log').read_text().splitlines()]
coeff=[r for r in rows if r[0]=='COEFFICIENT']
poly=[r for r in rows if r[0]=='POLYNOMIAL' and float(r[2])!=0]
offaxis=[r for r in rows if r[0]=='OFFAXIS']
sext=[r for r in rows if r[0]=='SEXT' and r[2]=='parametric-off']
for name,data in [('coefficient',coeff),('polynomial',poly),('offaxis',offaxis),('composition',sext)]:
 (out/(name+'.tsv')).write_text('\n'.join('\t'.join(r[2:]) for r in data)+'\n')
# Composition includes its textual case name; all other plotting columns are numeric.
gp=f'''set terminal pdfcairo enhanced color size 8.27in,11.69in font 'Helvetica,10'
set output '{out}/graphs.pdf'
set datafile separator '\\t'
set border linewidth 0.7
set grid back lc rgb '#dddddd' lw 0.4
set tics out nomirror
set key font ',8'
set style line 1 lc rgb '#1261a0' lw 1.2 pt 7 ps 0.6
set style line 2 lc rgb '#2b8c5a' lw 1.2 pt 5 ps 0.6
set style line 3 lc rgb '#c66a17' lw 1.2 pt 9 ps 0.6
errplot(x)=abs(x)<1e-16?1e-16:abs(x)
set multiplot layout 2,2 title 'Lie / tracking: integration, composition et troncature' font ',13' margins 0.13,0.97,0.09,0.91 spacing 0.13,0.12
set logscale xy
set xrange [0.8:10]
set yrange [1e-8:1e-2]
set xtics ('1' 1,'2' 2,'4' 4,'8' 8)
set format y '10^{{%L}}'
set xlabel 'nslice (controle de convergence)'
set ylabel 'Ecart du coefficient x p_x^2 k_2^2'
set title 'Flot continu / tracking du sextupole'
plot '{out}/coefficient.tsv' using ($1==2?$2:1/0):(errplot($3-$4)) with linespoints ls 1 title 'method=2', '{out}/coefficient.tsv' using ($1==4?$2:1/0):(errplot($3-$4)) with linespoints ls 2 title 'method=4'
set yrange [1e-17:1e-11]
set ylabel 'Maximum des ecarts de coefficients'
set title 'Meme composition DKD, six coordonnees'
plot '{out}/composition.tsv' using ($2==2?$3:1/0):(errplot($5)) with linespoints ls 1 title 'method=2', '{out}/composition.tsv' using ($2==4?$3:1/0):(errplot($5)) with linespoints ls 2 title 'method=4'
unset logscale x
set xrange [2.7:8.3]
set yrange [1e-16:1e-3]
set xtics 1
set xlabel 'Ordre de travail M (map comparee au degre 2)'
set ylabel 'Ecart du coefficient quadratique'
set title 'H = p (0.04 + q^2), polynome exact'
plot '{out}/polynomial.tsv' using 2:(errplot($3)) with linespoints ls 3 title 'exppb / flot ferme'
set xrange [0.7:5.3]
set yrange [1e-16:1e-3]
set xlabel 'Ordres de garde (ordre de travail = 2 + garde)'
set ylabel 'Maximum des ecarts au degre 2'
set title 'Sextupole, orbite initiale non stationnaire'
plot '{out}/offaxis.tsv' using ($1==0?$2:1/0):(errplot($3)) with linespoints ls 1 title 'x_0=0', '{out}/offaxis.tsv' using ($1==0.001?$2:1/0):(errplot($3)) with linespoints ls 2 title 'x_0=1 mm', '{out}/offaxis.tsv' using ($1==0.01?$2:1/0):(errplot($3)) with linespoints ls 3 title 'x_0=10 mm'
unset multiplot
unset output
'''
(out/'graphs.gp').write_text(gp);subprocess.run(['/usr/local/bin/gnuplot',str(out/'graphs.gp')],check=True)
styles=getSampleStyleSheet()
styles.add(ParagraphStyle(name='BodyFR',fontName='Helvetica',fontSize=9.5,leading=12.7,spaceAfter=7))
styles.add(ParagraphStyle(name='Formula',fontName='Courier',fontSize=9,leading=12,spaceBefore=3,spaceAfter=8))
for name in ['Heading1','Heading2']:styles[name].keepWithNext=True
flow=[]
def para(text,style='BodyFR'):flow.append(Paragraph(text,styles[style]))
def table(headers,rows,widths):
 content=[[Paragraph(str(x),styles['BodyFR']) for x in row] for row in [headers]+rows]
 t=Table(content,colWidths=widths,repeatRows=1)
 t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#dce7f0')),('VALIGN',(0,0),(-1,-1),'TOP'),('BOTTOMPADDING',(0,0),(-1,-1),6),('LINEBELOW',(0,0),(-1,0),.5,colors.HexColor('#16324f'))]))
 flow.extend([t,Spacer(1,10)])
para('Operateur de Lie et tracking','Title')
para('Audit reproductible des slides ATS 19 a 26 - 3 novembre 2026','Heading2')
para('<b>Resultat principal.</b> La meme composition de derives et de kicks, construite avec les Hamiltoniens et les API publiques de MAD-NG, reproduit le tracking Lua/C++ a environ 1.6e-15. Deux effets distincts expliquent des differences avec une exponentielle de Lie unique : l\'integration discrete du sextupole et la perte de fermeture des jets en presence d\'un champ non lineaire avec une composante constante.')
para('1. Ce qui est effectivement reproduit','Heading2')
table(['Cas','Constat'],[
 ['Slides 19-23 : derive','Formule analytique, premier crochet et exppb concordent aux ordres compares. Avec ou sans impulsion initiale non nulle, le plus grand ecart de Lie mesure est 2.4e-14, jusqu\'au degre six.'],
 ['Slide 24 : map au degre deux','La methode 4 reproduit le flot continu a l\'arrondi dans ce cas. Les Hamiltoniens sont construits un ordre au-dessus du degre compare.'],
 ['Slide 25 : sextupole nominal avec knob','La sensibilite affichee de premier ordre est reproduite. En revanche, les termes purement geometriques cubiques, omis dans l\'affichage de la slide, presentent une erreur d\'integration : l\'egalite globale a 1e-15 ne vaut pas pour toute cette map.'],
 ['Slide 26 : k2 nominal nul, po=2','La derive et la sensibilite de premier ordre en k2 sont exactes a l\'arrondi en methode 4. Les termes en k2^2 portent encore l\'erreur d\'integration. Les buffers d\'identite des parametres restent d\'ordre 1.']],[130,395])
para('2. Un coefficient discriminant de la slide 26','Heading2')
para('Pour L=0.5, le coefficient de x*p_x^2*k2^2 dans p_x vaut L^5/24 = 0.001302083333333333 dans le flot continu. Il se deduit directement de x\'\'=-(k2/2)*x^2, au second ordre en k2, avec y=p_y=p_t=0. La cinematique exacte ne modifie pas ce coefficient au degre considere.')
table(['Methode 4, nslice','Tracking','Tracking - flot continu'],[[r[3],f'{float(r[4]):.15g}',f'{float(r[4])-float(r[5]):.6e}'] for r in coeff if int(r[2])==4],[125,200,200])
para('Le premier nombre retrouve exactement celui imprime dans la slide. Chaque doublement de nslice divise cet ecart par 16. La composition DKD de Lie retrouve le tracking, tandis que l\'exponentielle du Hamiltonien total donne le flot continu. C\'est un controle de convergence a physique fixee, sans proposition de changer le defaut d\'integration.')
flow.append(PageBreak())
para('3. La composante constante du champ','Heading1')
para('Le Hamiltonien polynomial suivant isole le probleme sans element magnetique, sans approximation du Hamiltonien et sans integration numerique de reference :')
para('H(q,p) = p*(a + q^2),  a=0.04,  L=0.5.','Formula')
para('En posant c=sqrt(a), C=cos(c*L) et S=sin(c*L), son flot canonique exact est :')
para('q(L) = (q(0)*C + c*S)/(C - q(0)*S/c)<br/>p(L) = p(0)*(C - q(0)*S/c)^2.','Formula')
para('Le Hamiltonien est integralement represente des l\'ordre de travail 3. Pourtant, le coefficient de q(0)^2 dans q(L), compare au degre 2, varie encore avec l\'ordre de travail M :')
table(['Ordre M','Erreur du coefficient quadratique'],[[r[3],f'{float(r[4]):.8e}'] for r in poly],[125,400])
para('<b>Mecanisme.</b> Pour un champ qui s\'annule au point de developpement, la derivation de Lie preserve la filtration par degre : les grands ordres ne redescendent pas vers les petits. Avec une constante et une non-linearite active, des termes intermediaires peuvent monter puis redescendre. La projection appliquee a chaque crochet ne commute alors pas avec l\'exponentielle. Une convergence de la somme de Lie a ordre fixe ne garantit pas le jet du flot exact.')
para('Le contre-controle a=0 est exact a tous les ordres de travail examines. La difference ne vient donc ni d\'une erreur de signe du crochet ni de l\'absence d\'un terme de degre superieur dans H. Le test signale explicitement cette limitation attendue ; son statut PASS ne signifie pas que le cas a constante est correct au faible ordre.')
para('4. Consequence pratique pour les exemples','Heading2')
para('Sur le sextupole a orbite non stationnaire, une map cible de degre 2 peut conserver des termes errones meme avec H d\'ordre 3. Pour x0=10 mm, y0=2 mm, px0=0.001 et py0=0.0001, l\'ecart maximal passe de 1.23e-4 (ordre de travail 3) a 4.6e-15 (ordre 7). La reference est ici le tracking de methode 8 avec nslice=8 ; la variation de l\'ordre de garde est le controle decisif.')
para('Il faut donc conserver les deux controles : convergence de l\'integrateur et convergence de l\'ordre de travail. Les ordres de garde de ces exemples ne constituent pas une borne universelle. Le transport recentre sur l\'orbite ou une strategie de propagation adaptee aux champs constants demande un choix d\'API distinct des usages formels autour d\'un point fixe.')
para('<b>Convention longitudinale.</b> Le tracking utilise le temps relatif au trajet de reference. Ajouter p_t/beta0 au Hamiltonien de derive affiche dans les slides retablit ce repere : cela produit uniquement la translation temporelle de reference, sans modifier la dynamique transverse. Cette translation est testee explicitement ; aucun coefficient non constant n\'est efface.')
para('Verification et reproduction','Heading2')
snapshot=certificate['runtime_manifest']['commit'][:8]
para(f'146 controles dans chacun de quatre processus frais : Lua/C++, JIT actif/inactif. Les valeurs diagnostiques Lua/C++ sont identiques au bit pres pour chaque reglage du JIT. Instantane du binaire : <b>{snapshot}</b>. Aucun changement du code de production pour cet audit. Les scripts utilisent les API publiques de tracking, de cartes et de Lie ; les formules fermees servent de references independantes.')
para('Sources : ld_2512-mad_ats_slides.pdf, slides 19-26 ; exemple ex-drift/ex-drift-sext_liealg.mad. Scripts reproductibles : lie-tracking/check-lie.mad et verify.py. Les logs, empreintes du binaire/des scripts et le contre-exemple sont conserves dans le repertoire de preuves, verification.json. Les graphiques sont generes a partir de ces logs, sans relancer la physique.')
notes=out/'notes.pdf'
SimpleDocTemplate(str(notes),pagesize=pagesizes.A4,leftMargin=35,rightMargin=35,topMargin=35,bottomMargin=35).build(flow)
writer=PdfWriter();writer.append(notes);writer.append(out/'graphs.pdf')
final=out/'lie-tracking-audit.pdf'
with final.open('wb') as stream:writer.write(stream)
manifest={'verification_sha256':hashlib.sha256((evidence/'verification.json').read_bytes()).hexdigest(),'report_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'pdf_sha256':hashlib.sha256(final.read_bytes()).hexdigest(),'data_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in out.glob('*.tsv')}}
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(final);print('PAGES',len(PdfReader(final).pages))
