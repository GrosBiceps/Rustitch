<img src="../logo/rustitch_icon.svg" alt="Rustitch" width="72" align="right">

# Ce qu'il manque pour publier Rustitch

État au 5 décembre 2026 (version 0.9.0). Ce document liste ce qui manque avant de soumettre Rustitch à une revue de
bio-informatique ou de protéomique, par ordre d'importance. Chaque point indique pourquoi il compte et comment le
traiter.

## Où en est le projet

Acquis, documenté dans ce dépôt :

- sorties identiques octet par octet à Stitch 1.5 sur 14 jeux de données et 7 variantes de paramètres
  (`KNOWN_DIVERGENCES.md`) ;
- 14 à 67 fois plus rapide sur un run complet, 24 fois sur l'ensemble des 14 jeux ;
- résultat indépendant du nombre de cœurs et de l'ordre de calcul (65 essais) ; Windows et Linux ;
- audit de 6 bugs de Stitch qui modifient les séquences, chacun mesuré, avec une correction optionnelle
  (`docs/STITCH_BUGS_AUDIT.md`, `docs/BUG_COMBINED_READS.md`).

Ce qu'un relecteur relèvera en premier : l'algorithme est celui de Stitch. L'apport doit donc venir de ce que la
vitesse permet, de l'audit des bugs et de la validation. C'est là que se concentrent les manques.

## 1. Bloquant pour toute soumission

### 1.1 Prévenir les auteurs de Stitch

Stitch est développé par le laboratoire Snijder (Université d'Utrecht), qui travaille lui-même en Rust
(rustyms, mzcore). La licence MIT autorise le portage, mais publier une réécriture de leur logiciel accompagnée
d'une liste de ses bugs sans les avoir contactés exposerait le projet à un conflit évitable.

À faire :
- leur envoyer l'audit des bugs (`docs/STITCH_BUGS_AUDIT.md`) avec les corrections proposées en C# ;
- leur présenter Rustitch et proposer une collaboration (co-signature, intégration des corrections dans Stitch,
  ou reprise de Rustitch par leur équipe) ;
- attendre leur réponse avant toute soumission : s'ils corrigent Stitch ou préparent leur propre portage, la
  stratégie de publication change.

### 1.2 Élargir la validation

Le gain des corrections (118 → 108 résidus faux, 6 chaînes améliorées sur 16, test des signes p = 0,03) repose
sur les 9 benchmarks PEAKS fournis avec Stitch. Les 4 jeux Casanovo n'ont pas de séquence connue. C'est trop peu
pour une affirmation publiée.

À faire :
- rassembler des jeux publics d'anticorps à séquence connue, de préférence sur timsTOF et en Casanovo
  (jeux de référence de séquençage de novo d'anticorps, projets PRIDE avec séquence déposée) ;
- mesurer sur chaque jeu : identité avec la séquence attendue, erreurs par région (FR, CDR1-3), couverture, en
  mode Stitch exact et en mode corrigé ;
- fixer le protocole avant de regarder les résultats (jeux, métriques, options testées), pour éviter de choisir
  après coup ce qui marche ;
- rendre ces mesures reproductibles depuis ce dépôt (voir 2.1).

### 1.3 Montrer ce que la vitesse permet

« Même résultat, plus vite » ne suffit pas à justifier un article. Il faut un résultat qu'on ne pouvait pas
obtenir raisonnablement avec Stitch :
- assemblages qui n'aboutissaient pas (assemblages chimériques humain + souris arrêtés après 30 min) ;
- balayage systématique des paramètres (seuils Casanovo, `CutoffScore`, `AmbiguityThreshold`, nombre de templates
  recombinés) sur de nombreux jeux, impossible en pratique à 5–25 min par run ;
- analyse de nombreux échantillons cliniques dans un délai compatible avec la routine.

## 2. Reproductibilité depuis GitHub

### 2.1 Les chiffres doivent se reproduire depuis le dépôt seul

Aujourd'hui, les scripts de mesure lisent les benchmarks de Stitch hors du dépôt (`../../benchmark/`), et les
sorties de référence de Stitch C# (`tests/golden/out/`) ne sont pas versionnées. Un relecteur ne peut donc pas
refaire les comparaisons.

À faire :
- ajouter les benchmarks utilisés (les jeux fournis avec Stitch sont sous licence MIT) ou un script qui les
  télécharge à une version figée ;
- publier les sorties de référence de Stitch C# (archive Zenodo si elles sont trop lourdes pour Git) ;
- un script unique `scripts/reproduce_paper.sh` qui refait toutes les tables du papier ;
- documenter l'environnement exact (versions de Rust, de Stitch, de Casanovo, matériel).

### 2.2 Intégration continue

Aucune vérification automatique n'existe. À faire : GitHub Actions qui compile et lance `cargo test` sous
Windows et Linux à chaque push, plus `cargo clippy` et `cargo fmt --check`, et la comparaison avec un petit jeu
de référence versionné.

### 2.3 Versions et DOI

- publier une version 1.0.0 (tag Git + release GitHub avec binaires Windows et Linux) ;
- archiver chaque version sur Zenodo pour obtenir un DOI citable ;
- tenir un `CHANGELOG.md`.

## 3. Maturité du logiciel

| Élément | Manque actuel | À faire |
|---|---|---|
| `CITATION.cff` | absent | auteurs, version, DOI, citation de Stitch |
| Métadonnées `Cargo.toml` | pas de `license`, `repository`, `authors` | les compléter ; renommer la bibliothèque (`stitch` est pris sur crates.io) |
| Installation | compilation depuis les sources seulement | binaires dans les releases ; paquet bioconda ; éventuellement crates.io |
| `CONTRIBUTING.md` | absent | comment signaler un bug, proposer une modification, lancer les tests |
| Documentation de l'API | absente | `cargo doc` avec commentaires sur les fonctions publiques |
| Historique | quelques jours de développement | JOSS attend en général l'équivalent d'au moins trois mois de travail et un usage réel ; laisser le projet mûrir |
| Utilisation réelle | igpipe seulement | documenter les runs réalisés et, si possible, d'autres utilisateurs |

## 4. Fonctions manquantes (à justifier ou à ajouter)

Non portés, signalés par une erreur claire si demandés :
- relecture des spectres bruts (`RawDataDirectory`) et désambiguïsation I/L (`XleDisambiguation`) ;
- formats d'entrée autres que Casanovo (mzTab) et PEAKS (CSV) : Novor, pNovo, MaxNovo, mmCIF, FASTA et texte
  simple ;
- rapport JSON de Stitch.

Soit les porter, soit expliquer dans l'article pourquoi ils sont hors champ (igpipe n'en a pas besoin). Un
résumé JSON propre (meilleurs templates, scores, CDR) serait un plus pour les pipelines.

Écart connu à mentionner : sous Linux, des valeurs de support affichées dans le rapport HTML diffèrent au dernier
chiffre (fonction `log10` du système) ; FASTA et CSV restent identiques (`KNOWN_DIVERGENCES.md`, D7).

## 5. Intégrité et transparence

- **Assistance par IA** : le portage a été réalisé avec l'aide d'un assistant de programmation. La plupart des
  revues exigent de le déclarer. Il faut aussi que les auteurs puissent expliquer et défendre chaque choix
  technique en revue.
- **Données privées** : les jeux de patients utilisés pour la mise au point ne sont pas dans le dépôt et ne
  doivent pas y entrer ; les résultats publiés doivent reposer sur des jeux publics ou sur des données autorisées
  par le comité d'éthique.
- **Corrections optionnelles** : garder le mode identique à Stitch par défaut et présenter les corrections comme
  telles, avec leur effet mesuré et leurs limites (gain modeste, non garanti pour un échantillon donné).

## 6. Où publier

| Cible | Format | Ce qu'il faut en plus |
|---|---|---|
| Article de méthode igpipe (séquençage de novo d'Ig sur timsTOF) | Rustitch et l'audit en méthodes et en supplément | Le plus réaliste : la vitesse et les corrections y servent un résultat biologique |
| *Journal of Proteome Research*, numéro annuel consacré aux logiciels | Note technique | Validation élargie (1.2), reproductibilité (2), accord avec Snijderlab (1.1) |
| *Bioinformatics* (Application Note) ou *Bioinformatics Advances* | Note logicielle de 2 pages | Un apport net au-delà de la vitesse (1.3) |
| *Journal of Open Source Software* | Article court, relecture du code | Maturité du dépôt (3), quelques mois d'historique |

Ordre conseillé : 1.1 (contacter Snijderlab), puis 1.2 et 2.1 (validation reproductible), puis publication
d'abord dans l'article igpipe, et une note séparée seulement si les auteurs de Stitch y sont favorables et que
le projet a mûri.
