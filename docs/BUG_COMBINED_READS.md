<img src="../logo/rustitch_icon.svg" alt="Rustitch" width="72" align="right">

# Bug Stitch 1.5 : les reads fusionnés (`Combined`) ne pèsent rien dans le consensus

**Logiciel concerné** : Stitch 1.5.0 (C#, Snijderlab), reproduit à l'identique par Rustitch par défaut.
**Gravité** : moyenne. Les séquences reconstruites restent plausibles, mais la meilleure information disponible
(les peptides observés plusieurs fois) est ignorée pour choisir le consensus. Sur 9 benchmarks, corriger ce bug
améliore l'identité avec la séquence attendue sur 5 chaînes sur 16, sans jamais la dégrader.
**Statut dans Rustitch** : reproduit par défaut (pour rester comparable à Stitch). Correction disponible avec
l'option `--fix-combined`.

---

## 1. Résumé

Quand plusieurs reads de novo ont exactement la même séquence, Stitch les fusionne en un seul read de type
`Combined`. Ce read fusionné devrait avoir comme score positionnel (la confiance par acide aminé) la moyenne des
scores de ses reads. À cause d'un piège classique du C#, il démarre avec un score de **0 partout**. Ensuite, chaque
doublon supplémentaire est moyenné à partir de cette base nulle.

Résultat, pour un read fusionné à partir de k reads identiques :

| Nombre de reads identiques k | Score positionnel obtenu | Score attendu |
|---|---|---|
| 2 | 0 | (s1 + s2) / 2 |
| 3 | s3 / 3 | (s1 + s2 + s3) / 3 |
| k | (s3 + … + sk) / k | (s1 + … + sk) / k |

Les deux premiers reads sont toujours perdus. Avec seulement deux doublons, le cas le plus fréquent, le read
fusionné ne pèse **rien**. Sur le benchmark 2489, 251 des 398 reads fusionnés (63 %) n'ont que deux reads.

## 2. Pourquoi c'est un bug et pas un choix

### 2.1 Le mécanisme : un appel virtuel depuis un constructeur

Constructeur de base de tous les reads, `stitch/OpenReads/Read.cs`, ligne 58-59 :

```csharp
public General(AminoAcid[] sequence, FileRange? file, string id, NameFilter filter, string classId = null, double[] positional_score = null) {
    Sequence = new ReadSequence(sequence == null ? new AminoAcid[0] : sequence,
        positional_score ?? Enumerable.Repeat(Intensity, (sequence == null ? 0 : sequence.Length)).ToArray());
```

Sans score fourni, le score positionnel par défaut vaut `Intensity` répété sur toute la séquence. `Intensity` est
une propriété **virtuelle** (ligne 37).

La classe `Combined` (ligne 954) la redéfinit en fonction de ses enfants :

```csharp
public override double Intensity { get => Children.Count == 0 ? 0.0 : Children.Average(m => m.Intensity); }  // l. 957
public readonly List<General> Children = new List<General>();                                                  // l. 966

public Combined(AminoAcid[] sequence, NameFilter filter, List<General> children) : base(sequence, null, "Combined", filter) {
    Children = children;                                                                                       // l. 988
    this.SupportingSpectra.AddRange(children.SelectMany(c => c.SupportingSpectra));
}
```

Ordre d'exécution en C# lors de `new Combined(seq, filter, [read1, read2])` :

1. Les initialiseurs de champs de `Combined` s'exécutent : `Children = new List<General>()`, une liste **vide**.
2. Le constructeur de base `General(...)` s'exécute et appelle `Intensity`. C'est la version de `Combined` qui est
   appelée, mais `Children.Count == 0`, donc elle renvoie **0.0**.
3. Le score positionnel est fixé à `[0, 0, …, 0]`.
4. Seulement ensuite, le corps du constructeur de `Combined` remplace `Children` par `[read1, read2]`. Trop tard :
   le score n'est jamais recalculé.

C'est un piège connu du C#, documenté par la règle d'analyse CA2214 « Do not call overridable methods in
constructors ». Le constructeur de base voit l'objet dérivé dans un état incomplet.

### 2.2 La preuve que l'auteur voulait une moyenne

L'ajout d'un 3ᵉ doublon et des suivants passe par `AddChild` (ligne 992-995) :

```csharp
public void AddChild(General read) {
    Children.Add(read);
    Sequence.UpdatePositionalScore(read.Sequence.PositionalScore, Children.Count - 1);
}
```

qui appelle `stitch/Structs/ReadSequence.cs`, ligne 72-78 :

```csharp
this.PositionalScore[i] = (this.PositionalScore[i] * original_weight + positional_score[i]) / (original_weight + 1);
```

C'est une **moyenne glissante pondérée** : l'ancien score, qui représente `original_weight` reads, est combiné
avec le nouveau read. Pour un 3ᵉ read, `original_weight = 2` : la formule suppose que l'ancien score est déjà la
moyenne des deux premiers reads. Cette formule n'a de sens que si le score de départ est cette moyenne.
L'intention était clairement une moyenne de tous les reads identiques ; le zéro de départ la casse.

### 2.3 Où cela se produit

`stitch/OpenReads/OpenReads.cs`, `CleanUpInput`, lignes 698-700 : chaque séquence vue une 2ᵉ fois crée un
`Combined` à partir des deux premiers reads, et chaque séquence vue une 3ᵉ fois ou plus appelle `AddChild`.

## 3. Conséquences sur les résultats

Le score positionnel est la base du consensus. Dans `stitch/TemplateMatching/Template.cs` :

- ligne 243 : la contribution d'un read à une position du template est la moyenne de son score positionnel sur
  cette position (`cov`). Pour un read fusionné à deux enfants, elle vaut 0 ;
- ligne 280 et suivantes (`ConsensusSequence`) : l'acide aminé retenu à chaque position est celui dont la somme
  des contributions est maximale. Un read fusionné n'influence donc pas ce choix ;
- ligne 344 : la profondeur de couverture (depth of coverage) affichée dans les rapports est sous-estimée.

Ce qui **n'est pas** affecté : le score d'alignement des reads (`Alignment.Score`), donc le score des templates,
leur classement et le choix des templates recombinés. Seul le contenu du consensus et la profondeur de couverture
changent.

L'effet est contre-intuitif : les peptides observés plusieurs fois, donc les plus fiables, sont précisément ceux
qui comptent le moins.

### 3.1 Ampleur

Nombre de lignes de matchs de reads fusionnés dans le CSV TemplateMatching des 9 benchmarks Stitch
(`benchmark/*.txt`) : de 933 (2489) à 3 977 (107). Le phénomène est massif, pas marginal.

### 3.2 Effet mesuré de la correction

Identité de la meilleure séquence recombinée avec `benchmark/expected.fasta`, par alignement local
(`scripts/compare_expected.py`). Paramètres identiques, seule différence : `--fix-combined`.

| Chaîne | Stitch 1.5 (bug) | Corrigé | Écart |
|---|---|---|---|
| 1028 HC | 96.8 % | 97.6 % | +0.8 |
| 1028 LC | 97.2 % | 97.2 % | = |
| 107 HC | 100.0 % | 100.0 % | = |
| 107 LC | 100.0 % | 100.0 % | = |
| 227 HC | 88.1 % | 88.1 % | = |
| 227 LC | 93.0 % | **96.5 %** | **+3.5** |
| 2489 HC | 92.6 % | 92.6 % | = |
| 2489 LC | 97.2 % | 97.2 % | = |
| 2771 HC | 86.2 % | 86.9 % | +0.7 |
| 2771 LC | 90.7 % | 90.7 % | = |
| 3576 HC | 96.0 % | 96.8 % | +0.8 |
| 3576 LC | 94.5 % | 94.5 % | = |
| 3597 HC | 87.8 % | 88.6 % | +0.8 |
| 3597 LC | 98.1 % | 98.1 % | = |
| 3634 HC | 92.6 % | 92.6 % | = |
| 3634 LC | 91.1 % | 91.1 % | = |

Le jeu 218_2 n'a pas de séquence attendue. Les `rec.fasta` des 9 jeux changent tous (au minimum la profondeur de
couverture), mais l'identité n'augmente que sur 5 chaînes et ne baisse sur aucune.

En nombre de résidus erronés par rapport à la séquence attendue, sur les 16 chaînes : 118 avec Stitch, 110 avec
la correction (détail : [`STITCH_BUGS_AUDIT.md`](STITCH_BUGS_AUDIT.md)).

### 3.3 Les reads concernés sont les plus abondants

Les séquences fusionnées ne représentent que 15 à 23 % des séquences distinctes des benchmarks, mais **70 à 85 %
de l'aire totale** : ce sont les peptides vus plusieurs fois, les plus abondants et les mieux confirmés.

### 3.4 Données Casanovo réelles (igpipe)

Sur 4 jeux Casanovo sans séquence connue, la métrique proxy (peptides d'immunoglobulines confirmés par recherche
en base retrouvés dans les chaînes recombinées) progresse sur 2 jeux (Casanovo 3 : 30 → 32 peptides, couverture
49.8 % → 62.9 % ; Casanovo 4 : 167 → 170) et ne change pas sur les 2 autres. Aucune baisse.

Limites : 9 jeux à séquence connue et 4 jeux évalués par proxy. Le sens de l'effet est établi (amélioration ou
statu quo, jamais de dégradation) ; son ampleur sur d'autres types d'échantillons reste à mesurer.

## 4. Correction

### 4.1 Dans Stitch (C#)

Le plus simple et le plus fidèle à l'intention : calculer le score initial explicitement au lieu de dépendre
d'un appel virtuel dans le constructeur de base.

```csharp
public Combined(AminoAcid[] sequence, NameFilter filter, List<General> children)
    : base(sequence, null, "Combined", filter, null,
           children.Select(c => c.Sequence.PositionalScore)
                   .Aggregate((a, b) => a.Zip(b, (x, y) => x + y).ToArray())
                   .Select(s => s / children.Count).ToArray()) {
    Children = children;
    this.SupportingSpectra.AddRange(children.SelectMany(c => c.SupportingSpectra));
}
```

`AddChild` reste inchangé : avec une base correcte, sa moyenne glissante donne la moyenne exacte de tous les reads.

### 4.2 Dans Rustitch

```bash
rustitch run mon_batchfile.txt --fix-combined
```

Le read fusionné démarre alors avec la moyenne des scores de ses deux premiers reads, puis `AddChild` continue la
moyenne glissante comme prévu. Implémentation : `stitch/src/open_reads.rs` (`clean_up_input`) et
`stitch/src/fixes.rs`.

Sans l'option, Rustitch reproduit le comportement de Stitch 1.5 à l'octet près, pour rester comparable au
logiciel d'origine.

## 5. Reproduire

### 5.1 Voir le bug dans un rapport Stitch C#

Ouvrir dans le rapport HTML une page `report/reads/Combined_XXX.html` :

- read fusionné de **2 reads** (« Number of combined reads : 2 ») : le graphe « Positional Score » affiche des
  barres `height:NaN` (tous les scores valent 0, la normalisation fait 0/0). Exemple vérifié : benchmark 2489,
  `Combined_003.html` et `Combined_004.html` ;
- read fusionné de **3 reads** : barres autour de 33 %, c'est-à-dire s3 / 3, alors que les reads d'origine ont une
  confiance proche de 100 %. Exemple : `Combined_009.html`.

### 5.2 Mesurer l'effet de la correction

```bash
# Comportement Stitch 1.5 (bug), identique au C#
rustitch run tests/golden/batch/227.txt --out bug/227
# Comportement corrigé
rustitch run tests/golden/batch/227.txt --fix-combined --out fixed/227
# Identité avec benchmark/expected.fasta (le script lit <dossier>/<jeu>/rec.fasta)
python scripts/compare_expected.py bug
python scripts/compare_expected.py fixed
```
