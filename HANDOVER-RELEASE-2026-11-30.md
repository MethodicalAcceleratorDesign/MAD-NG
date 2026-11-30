# Passation de la validation MAD-NG 1.2 — 30 novembre 2026

Le candidat de calcul et de packaging est `8666fdcba8ac444d2dc7a1dd3511c626e89991fb` sur `dev` dans `/Users/ldeniau/Projects/madng`. Les sept corrections P2/P3 se terminent à `14d27960`. `8666fdcb` fixe macOS 15.0 pour arm64 et x86_64 dans les deux Makefiles, madchain, la recette LuaJIT et le README. Les 16 662 tests des modules concernés passaient sur les deux architectures macOS avant la reliaison pour macOS 15. Le tag et la publication sont réservés à l’utilisateur.

## Corpus en cours

**Ne pas lancer un deuxième corpus tant que le lanceur actuel est actif.** Les 58 exécutions sont volontairement en série, un processus MAD-NG à la fois, un thread OpenMP. Au relevé de passation, **28/29 arm64** et **27/29 Rosetta**, sans échec parmi les résultats consignés. Dernier lancement au relevé, `START intel 4 examples/ex-fcc_ee-chroma/match_3rdchroma.mad`, PID du calcul `69776`. Le journal reste la source de l’état actualisé. L’identifiant du terminal Codex qui a lancé la campagne est `24590`.

- [Journal du corpus](/Users/ldeniau/Documents/Codex/2026-11-29/fai/work/release-15/corpus.log)
- [Points de reprise arm64](/Users/ldeniau/Documents/Codex/2026-11-29/fai/work/release-15/corpus-results/arm/results.json) et [Rosetta](/Users/ldeniau/Documents/Codex/2026-11-29/fai/work/release-15/corpus-results/intel/results.json)
- [Relevé du processus lors de la passation](/Users/ldeniau/Documents/Codex/2026-11-29/fai/work/release-15/handover-process.log)
- [Rapport de validation au dernier relevé](/Users/ldeniau/Documents/Codex/2026-11-29/fai/outputs/validation-mad-ng-1.2-macos15.md)

Le troisième ordre chromatique FCC-ee sur arm64 a reproduit FMIN en 42 appels, objectif `8,5165502537925e-06`. Le même cas tourne sous Rosetta au relevé. `ex-lhc-f2002` reste ensuite à exécuter sur les deux binaires. Les variantes déjà terminées et les cas rapides sont dans les deux fichiers JSON. Les entrées et budgets historiques sont conservés, dont 100 appels au maximum dans les deux cas longs configurés. Un succès du script exige son marqueur de fin et un code de sortie zéro. Les arrêts du solveur restent visibles séparément.

Commandes de suivi ou de reprise, depuis `/Users/ldeniau/Documents/Codex/2026-11-29/fai`.

```bash
r="$PWD/work/release-15"
tail -20 "$r/corpus.log"
# Si le lanceur et son enfant ont quitté avant les deux SUMMARY 29 / 29
/bin/bash "$r/corpus.sh" "$r" >> "$r/corpus.log" 2>&1
# Une fois le corpus terminé
python3 "$r/report.py"
# Comparaison ciblée ancien/nouveau x86_64, à exécuter en série après le corpus
python3 "$r/compare-intel.py" > "$r/compare-intel.log" 2>&1
```

Le lanceur reprend par les entrées non terminées. L’ancien x86_64 de la comparaison ciblée est celui de `26b566ee`. Les quatre cas sélectionnés sont CLIC FFS, FCC-ee booster chroma, FCC-ee solénoïdes et correction LHC. Des écarts de parcours et de petits résidus sont visibles dans la comparaison actuelle Rosetta contre l’ancien arm64. Cette comparaison mélange architecture et version.

## Performances sur le candidat

Sept paires après échauffement, runs alternés, temps mural et CPU. LHC B1 injection 450 GeV, RF 8 MV, et FCC-ee Z à 45,6 GeV/c. La machine avait une charge de fond et aucun des relevés préalables n’a atteint 90 % de CPU inactif. Médianes murales sans radiation de 0,632 s (LHC) et 0,648 s (FCC-ee) sur arm64, 1,289 s et 1,327 s sous Rosetta. Surcoût mural de la dernière passe de +35,7 % et +64,6 % sur arm64, +27,7 % et +40,4 % sous Rosetta. Les séries au repos restent à faire. Les médianes, bornes min–max et temps de recherche d’orbite sont dans le rapport. Si l’hôte est au repos après le corpus, répéter en gardant les journaux de cette première campagne.

- [Journal des médianes et des phases](/Users/ldeniau/Documents/Codex/2026-11-29/fai/work/release-15/perf/summary.txt)
- [Pilote de mesure](/Users/ldeniau/Documents/Codex/2026-11-29/fai/work/release-15/perf/run.sh)

## Paquets et manuel

Les deux archives ont été extraites et les binaires sont identiques aux exécutables mesurés. Les en-têtes Mach-O indiquent macOS 15.0 minimum. Sur le M1 sous macOS 15.8.1, les deux exécutables lient libSystem, démarrent hors de l’arbre source, affichent l’aide embarquée, reproduisent l’exemple radiatif du manuel et passent les onze contrôles du lanceur. L’arm64 a une signature ad hoc valide. Le x86_64 est sans signature et a été testé sous Rosetta. macOS 15.0 exactement et Intel physique restent hors de la couverture de cet hôte.

- [Paquet arm64](/Users/ldeniau/Documents/Codex/2026-11-29/fai/outputs/madng-1.2-macos/madng-1.2.0-macos-arm64.tar.gz)
- [Paquet x86_64](/Users/ldeniau/Documents/Codex/2026-11-29/fai/outputs/madng-1.2-macos/madng-1.2.0-macos-x86_64.tar.gz)
- [Sommes SHA-256](/Users/ldeniau/Documents/Codex/2026-11-29/fai/outputs/madng-1.2-macos/SHA256SUMS)

Le gitlink du manuel est `7ea976b8ce734f25f08f15d28bd786d950466863`. Le HTML correspondant compile localement. Le contrôle public en lecture seule a trouvé `6e2a8b7` sur la branche master et GitHub API a répondu HTTP 422 pour le commit du candidat. Rendre le commit du manuel accessible avant de publier le tag, puis contrôler à nouveau sa résolution. L’autorisation réseau utilisée couvrait la consultation. Aucun dépôt ou tag n’a été publié.

- [Vérification GitHub](/Users/ldeniau/Documents/Codex/2026-11-29/fai/work/release-15/doc-remote.log) · [HTML du manuel](/Users/ldeniau/Documents/Codex/2026-11-29/fai/work/p2p3/manual/html/index.html)
