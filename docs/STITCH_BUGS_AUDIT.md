<img src="../logo/rustitch_icon.svg" alt="Rustitch" width="72" align="right">

# Audit des bugs de Stitch 1.5 affectant les résultats

**Contexte** : pendant le portage de Stitch 1.5 (C#) en Rust (Rustitch), chaque ligne du code C# a été transcrite.
Ce document recense les défauts du code C# qui modifient les résultats, mesure l'effet de chacun, et indique
comment l'activer dans Rustitch.
**Principe** : Rustitch reproduit Stitch à l'identique **par défaut** (vérifié à l'octet près sur 14 jeux de
données). Chaque correction est une option `--fix-…` désactivée par défaut, pour mesurer son effet avec
`rustitch diff` et garder la comparabilité avec le logiciel d'origine.

## Synthèse

| # | Défaut | Où (C#) | Effet mesuré | Option Rustitch | Recommandation |
|---|---|---|---|---|---|
| 1 | Reads fusionnés à score positionnel nul | `OpenReads/Read.cs` l. 954-995 | **Le plus important des six** : −8 erreurs sur 118, 5 chaînes améliorées, aucune dégradée ; +2/+3 peptides confirmés sur Casanovo | `--fix-combined` | **Activer** |
| 2 | Aire des reads fusionnés perdue | `Read.cs` l. 961, `Template.cs` l. 102 | Rapport HTML uniquement : 70 à 85 % de l'aire absente des totaux | `--fix-combined-area` | Activer pour lire les aires |
| 3 | Couvertures décalées lors de la jonction CDR3 | `RunParameters/Run.cs` l. 341, 353-356 | Faible : −1 erreur (3576 HC), quelques résidus de jonction changés | `--fix-join-doc` | Activer |
| 4 | Pénalité d'extension sur un gap existant jamais appliquée | `Structs/Alignment.cs` l. 113 | Très faible : −1 erreur (3634 HC) | `--fix-gap-extend` | Activer |
| 5 | Scores par résidu de Casanovo ≥ 5 ignorés | `OpenReads/OpenReads.cs` l. 633 | Change le consensus, **aucun gain mesurable** sur les chaînes reconstruites | `--fix-casanovo-scores` | Optionnel, à évaluer |
| 6 | Fin de l'empan de read non corrigée (unicité localisée) | `RunParameters/EnforceUnique.cs` l. 126-127 | **Aucun** effet sur les 13 jeux | `--fix-span-end` | Sans importance |

`--fix-all` active les six. Sur les 9 benchmarks à séquence connue : 118 erreurs avec Stitch, **108** avec
`--fix-all`, et aucune chaîne n'est dégradée.

## Les corrections améliorent-elles la reconstruction ?

**Oui, mais modestement, et sans garantie pour un run donné.**

Ce que les mesures établissent :

- **Le sens de l'effet est fiable.** Sur les 16 chaînes à séquence connue, `--fix-all` améliore 6 chaînes, n'en
  dégrade aucune et laisse les 10 autres inchangées (test des signes : p = 0,03 bilatéral). `--fix-combined` seul :
  5 améliorées, 0 dégradée (p = 0,06).
- **L'ampleur est faible.** Sur 1 880 résidus attendus, l'identité passe de 93,7 % (Stitch) à 94,2 %
  (`--fix-combined`) et 94,3 % (`--fix-all`) : 10 erreurs corrigées sur 118, soit environ une erreur sur douze.
  Les gains se concentrent sur quelques chaînes (227 LC : 8 → 4 erreurs) ; ailleurs le gain est de 0 ou 1 résidu.
- **Les grosses erreurs restent.** Les chaînes les plus fausses (227 HC : 15 erreurs, 2771 HC : 17 ou 18,
  3597 HC : 14 ou 15) ne s'améliorent presque pas. Leurs erreurs viennent des limites de la méthode (couverture des
  reads, CDR3, choix des templates), pas de ces défauts.
- **Sur données Casanovo réelles, l'effet n'est pas démontré.** Sur 4 jeux sans séquence connue, `--fix-combined`
  retrouve plus de peptides confirmés sur 2 jeux (+2, +3) et autant sur les 2 autres ; `--fix-all` en perd 1 sur un
  jeu. Avec 4 jeux et des écarts de quelques peptides, ce n'est pas statistiquement concluant.

Ce que les mesures ne permettent **pas** d'affirmer :

- qu'un run donné est mieux reconstruit avec les corrections : sur la plupart des chaînes le résultat est
  identique, et un changement local peut aller dans les deux sens ;
- que le gain observé sur les 9 benchmarks PEAKS se transpose tel quel aux données Casanovo, ni à d'autres
  espèces ou isotypes.

Pourquoi les activer malgré tout : les défauts 1 à 4 sont des erreurs de code avérées (le code ne fait pas ce que
son auteur a écrit qu'il devait faire), leur correction ne dégrade aucune chaîne mesurée, et le défaut 1 donne un
poids nul aux peptides observés plusieurs fois, c'est-à-dire aux plus fiables.

Recommandation :

| Usage | Options |
|---|---|
| Comparaison avec Stitch, diagnostic de référence | aucune (sortie identique à Stitch 1.5) |
| Meilleure reconstruction | `--fix-combined --fix-combined-area --fix-join-doc --fix-gap-extend` |
| À éviter pour l'instant | `--fix-casanovo-scores` (et donc `--fix-all`) : aucun gain mesuré, −1 peptide sur un jeu |

Pour savoir si un run précis est mieux reconstruit, le lancer dans les deux modes, repérer les positions qui
changent avec `rustitch diff`, et vérifier ces positions avec des données indépendantes (peptides confirmés par
recherche en base, autre enzyme, séquençage).

## Méthode de mesure

- **Jeux avec séquence connue** : les 9 benchmarks PEAKS de Stitch (`benchmark/*.txt`), 16 chaînes avec séquence
  attendue (`benchmark/expected.fasta`, le jeu 218_2 n'en a pas). Métrique : nombre de résidus de la séquence
  attendue non retrouvés par la meilleure chaîne recombinée (alignement local, I = L), `scripts/measure_fixes.py`.
- **Jeux Casanovo réels (igpipe)** : 4 jeux sans séquence d'anticorps connue. Métrique proxy : peptides
  d'immunoglobulines confirmés par recherche en base (Sage, PSM cibles) retrouvés exactement dans les chaînes
  recombinées, et part des chaînes qu'ils couvrent, `scripts/measure_truth_peptides.py`.
- **Ampleur des changements** : résidus modifiés (distance de Levenshtein) par rapport à Stitch, dans les
  séquences recombinées (`rec.fasta`) et dans les consensus de TemplateMatching (`tm.fasta`).
- Paramètres identiques aux batchfiles d'origine ; une seule option change à la fois, plus `--fix-all`.
- Reproduction : `bash scripts/measure_fixes.sh` puis `python scripts/measure_fixes.py`.

## Résultats détaillés

### Erreurs par rapport à la séquence attendue (benchmarks PEAKS)

| Chaîne | Stitch | combined | join-doc | span-end | gap-extend | casanovo-scores | all |
|---|---|---|---|---|---|---|---|
| 1028 HC | 4 | **3** | 4 | 4 | 4 | 4 | **3** |
| 1028 LC | 3 | 3 | 3 | 3 | 3 | 3 | 3 |
| 107 HC | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 107 LC | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 227 HC | 15 | 15 | 15 | 15 | 15 | 15 | 15 |
| 227 LC | 8 | **4** | 8 | 8 | 8 | 8 | **4** |
| 2489 HC | 9 | 9 | 9 | 9 | 9 | 9 | 9 |
| 2489 LC | 3 | 3 | 3 | 3 | 3 | 3 | 3 |
| 2771 HC | 18 | **17** | 18 | 18 | 18 | 18 | **17** |
| 2771 LC | 11 | 11 | 11 | 11 | 11 | 11 | 11 |
| 3576 HC | 5 | **4** | **4** | 5 | 5 | 5 | **3** |
| 3576 LC | 6 | 6 | 6 | 6 | 6 | 6 | 6 |
| 3597 HC | 15 | **14** | 15 | 15 | 15 | 15 | **14** |
| 3597 LC | 2 | 2 | 2 | 2 | 2 | 2 | 2 |
| 3634 HC | 9 | 9 | 9 | 9 | **8** | 9 | **8** |
| 3634 LC | 10 | 10 | 10 | 10 | 10 | 10 | 10 |
| **Total** | **118** | **110** | **117** | **118** | **117** | **118** | **108** |

(La colonne casanovo-scores est identique à Stitch : les benchmarks sont des données PEAKS.)

### Peptides confirmés retrouvés (Casanovo, igpipe)

| Jeu (peptides Ig confirmés) | Stitch | combined | casanovo-scores | all |
|---|---|---|---|---|
| Casanovo 1 (55) | 34 / 63.3 % | 34 / 63.3 % | 34 / 63.3 % | 34 / 63.3 % |
| Casanovo 2 (97) | 58 / 86.2 % | 58 / 86.2 % | 58 / 86.2 % | 57 / 84.8 % |
| Casanovo 3 (83) | 30 / 49.8 % | **32 / 62.9 %** | 30 / 49.8 % | **32 / 62.9 %** |
| Casanovo 4 (566) | 167 / 74.9 % | **170 / 76.4 %** | 167 / 74.9 % | 168 / 75.8 % |

Format : peptides retrouvés / part des chaînes recombinées couverte par ces peptides. La seule baisse (Casanovo 2
en `all`, −1 peptide) vient de la combinaison avec `--fix-casanovo-scores`.

### Ampleur des changements (résidus modifiés par rapport à Stitch)

| Jeu | Sortie | combined | join-doc | span-end | gap-extend | casanovo-scores | all |
|---|---|---|---|---|---|---|---|
| 9 benchmarks (somme) | rec.fasta | 64 | 9 | 0 | 1 | 0 | 73 |
| 9 benchmarks (somme) | tm.fasta | 2 172 | 0 | 0 | 0 | 0 | 2 172 |
| 4 jeux Casanovo (somme) | rec.fasta | 2 015 | 0 | 0 | 0 | 2 031 | 3 352 |
| 4 jeux Casanovo (somme) | tm.fasta | 1 985 | 0 | 0 | 0 | 2 012 | 3 256 |

Les sommes portent sur toutes les séquences, y compris les templates leurres et les templates peu couverts : la
plupart de ces changements touchent des séquences qui ne sont pas retenues comme résultat.

## Description des défauts

### 1. Reads fusionnés à score positionnel nul

Document détaillé : [`BUG_COMBINED_READS.md`](BUG_COMBINED_READS.md). Quand plusieurs reads ont la même séquence,
Stitch les fusionne. À cause d'un appel virtuel dans le constructeur de base (règle CA2214), le read fusionné
démarre avec une confiance de 0 partout. Avec deux doublons il ne pèse rien dans le consensus ; avec k doublons,
les deux premiers sont perdus.

Pourquoi c'est important : ces reads sont les peptides observés plusieurs fois. Ils ne représentent que 15 à 23 %
des séquences distinctes mais **70 à 85 % de l'aire totale** des benchmarks. Stitch ignore donc pour le consensus
précisément les peptides les plus abondants et les mieux confirmés.

### 2. Aire des reads fusionnés perdue

`Combined` déclare `public new double TotalArea` (l. 961) : `new` **masque** le champ de la classe de base au lieu
de le redéfinir. Le code qui manipule les reads comme `General`, par exemple `Template.AddMatch` (l. 102,
`TotalArea += match.ReadB.TotalArea`), lit le champ de base, qui vaut 0 pour un read fusionné.

| Benchmark | Séquences fusionnées | Aire absente des totaux |
|---|---|---|
| 1028 | 720 / 4 443 | 76.8 % |
| 107 | 1 245 / 5 878 | 82.6 % |
| 218_2 | 873 / 3 808 | 85.3 % |
| 227 | 728 / 3 666 | 75.1 % |
| 2489 | 398 / 2 593 | 69.9 % |
| 2771 | 697 / 3 988 | 73.0 % |
| 3576 | 838 / 4 407 | 78.5 % |
| 3597 | 753 / 3 831 | 78.4 % |
| 3634 | 658 / 3 223 | 78.6 % |

Effet : uniquement le rapport HTML (colonnes « Total Area », « Unique Area », vue « Highest Area »). Les FASTA et
CSV ne sont pas touchés. Les aires affichées par Stitch représentent environ un quart de l'aire réelle des reads
placés, et le template « de plus grande aire » peut être faux.

### 3. Couvertures décalées lors de la jonction CDR3

Lors de la recombinaison V * J, Stitch aligne la fin du segment V et le début du segment J pour reconstruire la
CDR3. Quand les deux séquences ne s'accordent pas, il choisit l'acide aminé du côté le mieux couvert. Ces
couvertures sont mal alignées sur les résidus de deux façons (`Run.cs`) :

- l. 341 : la couverture est répétée selon la longueur couverte sur le template (`SequenceOption.Length`) au lieu
  du nombre de résidus du consensus. Le tableau de couvertures n'a donc pas la même longueur que la séquence ;
- l. 353-356 : après avoir retiré les X de remplissage (`GapTail`/`GapHead`, 20 par défaut), Stitch retire
  `20 − (nombre de X retirés)` couvertures au lieu du nombre de X retirés. Quand les 20 X sont retirés, aucune
  couverture n'est retirée. Les « 5 derniers résidus » comparés reçoivent alors les couvertures de la zone de X.

Les décisions à la jonction se basent donc sur des couvertures qui n'appartiennent pas aux résidus comparés.
Effet mesuré : 9 résidus de jonction changés sur les 9 benchmarks, 3576 HC passe de 5 à 4 erreurs.

### 4. Pénalité d'extension sur un gap existant jamais appliquée

`Alignment.cs` l. 113 : `seq_a[index_a - 1] == scoring_matrix.GapChar` compare un `AminoAcid` (struct) avec un
`char`. Le seul opérateur `==` applicable est `==(AminoAcid, object)`, qui teste `obj is AminoAcid` : un `char`
n'en est pas un, la comparaison est **toujours fausse**. La règle prévue (un gap face à un `.` déjà présent coûte
la pénalité d'extension, pas d'ouverture) ne s'applique jamais. Les séquences ne contiennent un `.` que lorsqu'une
jonction CDR a échoué (Stitch insère alors un `.` dans le template recombiné), d'où un effet très faible :
1 résidu, 3634 HC passe de 9 à 8 erreurs.

### 5. Scores par résidu de Casanovo ≥ 5 ignorés

`OpenReads.cs` l. 633 cherche la colonne `opt_ms_run[1]_aa_scores` (nom utilisé jusqu'à Casanovo 4). Casanovo
5.2.2, utilisé par igpipe, écrit `opt_global_aa_scores`. La colonne n'est pas trouvée, sans message d'erreur, et
chaque résidu reçoit une confiance de 1.0. Vérifié sur les 4 jeux igpipe : 83 687 PSM retenus, longueurs des
scores toutes cohérentes avec les séquences, médiane 0.99, mais 10 % des résidus sous 0.5 sur les jeux Casanovo 1 et 2.

Ce n'est pas un bug de logique mais une incompatibilité de format. Lire ces scores modifie fortement les
consensus (≈ 2 000 résidus sur les 4 jeux) sans améliorer les chaînes reconstruites selon la métrique proxy, et
en combinaison il fait perdre 1 peptide sur Casanovo 2. À évaluer sur des données à séquence connue avant de
l'activer en production.

### 6. Fin de l'empan de read non corrigée

`EnforceUnique.cs` l. 126-127, `GetSpan` : pour le début de l'empan d'un read, Stitch retire les X du template et
rajoute les X supprimés (`start + count_x - insertions`). Pour la fin, la variable `insertions` est calculée puis
ignorée (`end = end - count_x`). Asymétrie manifestement involontaire, mais **aucun effet** sur les 13 jeux : les
alignements finissent rarement par des X supprimés.

## Ce qui a été vérifié et n'est pas un bug

- `ScoringMatrix.Index` multiplie par la taille de l'alphabet au lieu de taille + 1 : la numérotation obtenue est
  une numération bijective, sans collision. Sans effet.
- `HelperFunctionality.Combinations` ne génère pas de vraies combinaisons mais couvre tous les multi-ensembles
  utiles aux scores d'échange : la matrice de scores obtenue est la même.
- Les autres particularités reproduites par Rustitch (ordre des tris instables, arrondis .NET, tri en place des
  templates par le rapport HTML, identifiants `REC-0-1_002`, index de groupe « Decoy ») sont listées dans
  `KNOWN_DIVERGENCES.md` ; elles n'affectent pas les séquences des configurations testées.

### Dépendances à l'environnement et concurrence

Recherche des entrées « ambiantes » du code C# (culture, horloge, hasard, threads), sur le modèle du skill
`detect-static-dependencies` de [dotnet/skills](https://github.com/dotnet/skills) :

- **Culture** : `Program.cs:18` force `en-GB` pour tout le processus (la culture suit les tâches de
  `Parallel.ForEach`). Les `double.TryParse` / `Convert.ToDouble` des batchfiles et des fichiers PEAKS/Casanovo ne
  dépendent donc pas de la langue de Windows (pas de piège virgule/point sur un poste français).
- **Horloge** : `DateTime.Now` sert seulement à l'horodatage du rapport HTML et aux motifs `{date}`/`{time}` des
  chemins. Sans effet sur les résultats.
- **Hasard** : un seul `new Random(42)` (choix du groupe externe de l'arbre phylogénétique), graine fixe.
- **Concurrence, TemplateMatching** (`Run.cs:189`) : chaque segment est aligné dans un thread, puis
  `matches[read].AddRange(...)` est appelé sur des listes partagées sans verrou. Deux effets possibles :
  1. *ordre des matchs selon l'ordre d'arrivée des threads* : mesuré sans effet. Rustitch a été relancé avec
     l'ordre des segments inversé et 4 ordres aléatoires sur les 13 jeux (9 benchmarks + 4 Casanovo) :
     65 comparaisons sur 65 identiques à l'octet près (FASTA, CSV, rapport HTML) ;
  2. *entrées perdues ou exception* (écritures concurrentes de `List<T>`) : possible en théorie, jamais observé
     sur 28 exécutions C# de référence (14 jeux × 2), toutes identiques entre elles et à Rustitch. Si cela arrive,
     des matchs disparaissent sans message. Rustitch n'a pas ce risque (fusion séquentielle).
- **Concurrence, rapport HTML** : les pages annexes (reads, templates) sont générées en parallèle mais n'utilisent
  aucun des compteurs statiques (`graph_counter`, `table_counter`, collapsible) : pas de course. `Template.AddMatch`
  est protégé par un verrou.
- **Plateforme** : `Math.Log10` (intensité des reads PEAKS) dépend de la bibliothèque mathématique du système.
  Stitch C# exécuté sous Linux donne des valeurs de support HTML qui diffèrent de Windows au dernier chiffre ;
  les séquences FASTA et les CSV ne changent pas. Rustitch suit la même règle (voir `KNOWN_DIVERGENCES.md`, D7).

## Limites

- 9 benchmarks PEAKS à séquence connue et 4 jeux Casanovo évalués par proxy : suffisant pour établir le sens de
  chaque effet, pas pour le quantifier sur tous les types d'échantillons (polyclonaux, autres espèces).
- La métrique proxy Casanovo ne détecte que les peptides présents en base ; une amélioration hors de ces peptides
  n'est pas visible.
- Les corrections 3 à 6 sont une interprétation de l'intention du code C#, comme le correctif 1. Le correctif 5
  change une source de données ; il est le moins sûr.

## Utilisation

```bash
rustitch run batch.txt                       # identique à Stitch 1.5
rustitch run batch.txt --fix-combined        # correctif le plus utile
rustitch run batch.txt --fix-combined --fix-combined-area --fix-join-doc --fix-gap-extend   # recommandé
rustitch run batch.txt --fix-all             # tous, y compris casanovo-scores
rustitch diff sortie_corrigee/ sortie_stitch/   # voir ce qui change
```
