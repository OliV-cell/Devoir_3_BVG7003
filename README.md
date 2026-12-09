# Devoir 3 — BVG-7003 : Guide et Pipeline d'analyse GWAS avec `rMVP`

## 1. Vue d'ensemble du projet et source des données

Ce dépôt GitHub présente un guide complet et un pipeline **R** reproductible basé sur le package **`rMVP`** pour réaliser une étude d'association pangénomique (**GWAS**, *Genome-Wide Association Study*) chez le soya africain (*Glycine max*), de l'installation des outils jusqu'à l'interprétation des résultats.

### Source des données

- **Article de référence** : Torkamaneh D., Chalifour F.-P., Beauchamp C. J., Agrama H., Boahen S., Maaroufi H., Rajcan I., & Belzile F. (2020). *Genome-wide association analyses reveal the genetic basis of biomass accumulation under symbiotic nitrogen fixation in African soybean*. **Theoretical and Applied Genetics**, 133, 665–676. DOI : [10.1007/s00122-019-03499-7](https://doi.org/10.1007/s00122-019-03499-7).
- **Jeu de données** : fichiers de génotypage SNP (HapMap) et de phénotypage issus du jeu de données Figshare associé à l'étude, accompagnés du fichier d'annotation génomique *Glycine max* Wm82.a1.v1 (`.gff3.gz`).

### Structure du dépôt

```text
Devoir_3_BVG7003/
├── README.md                                                     # Guide complet étape par étape et interprétation
├── .gitignore                                                    # Ignore les fichiers temporaires (output/, *.log, .DS_Store)
├── Script/
│   ├── Pipeline.r                                                # Script R complet (QC, ACP, GWAS GLM, annotation GFF3, graphiques)
│   └── test_pipeline.r                                           # Script R identique préconfiguré sur les données de test (Chr 13)
├── data/
│   ├── African_SNPs.hmp.txt                                      # Jeu complet : 78 453 SNPs, 298 individus, 20 chromosomes
│   ├── Phenotype_African.txt                                     # Jeu complet : 281 lignées, 9 traits phénotypiques
│   ├── African_GWAS_MSS.txt                                      # Tableau de référence combiné phénotypes / SNPs sélectionnés
│   ├── glyma.Wm82.gnm1.ann1.DvBy.gene_models_main.gff3.gz        # Annotations de gènes Glycine max (Wm82.a1.v1)
│   └── test_data/                                                # Sous-ensemble léger pour tester rapidement le flux de travail
│       ├── African_SNPs_chr13.hmp.txt                            # Chromosome 13 uniquement (4 155 SNPs, 298 individus, ~2,5 Mo)
│       └── Phenotype_SDWi_SDWf_test.txt                          # Trait unique SDWi/SDWf (281 lignées)
└── results/                                                      # Fichiers de sortie de référence
    ├── PCA_scree_plot.png                                        # Scree plot pour le choix optimal des PCs
    ├── Manhattan_SDWi.SDWf_GLM_annotated.png                     # Diagramme de Manhattan GLM annoté avec les gènes candidats
    ├── P.value.Rectangular-Manhattan.SDWi.SDWf_GLM.jpg           # Diagramme de Manhattan GLM généré par rMVP
    ├── P.value.QQplot.SDWi.SDWf_GLM.jpg                          # Diagramme QQ (GLM)
    ├── Significant_SNPs_SDWi.SDWf.txt                            # SNPs significatifs (< Bonferroni) annotés avec leurs gènes
    └── test_run/                                                 # Sorties de référence générées par Script/test_pipeline.r (Chr 13)
```

### Données d'entrée et données de test

- **Jeu de données complet (`data/`)** :
  - `data/African_SNPs.hmp.txt` : format HapMap standard (11 colonnes de métadonnées + **298 individus** × **78 453 SNPs** sur 20 chromosomes).
  - `data/Phenotype_African.txt` : tableau tabulé de **281 lignées** (`Sample`) et **9 traits** : `SDW`, `RDW`, `NDW/SDW ratio`, `NN`, `NDW`, `SDWi/SDWf`, `RDWi/RDWf`, `nNDW`, `NDW/RDW ratio`.
  - `data/glyma.Wm82.gnm1.ann1.DvBy.gene_models_main.gff3.gz` : annotations officielles des modèles de gènes du génome de référence *Glycine max* (`Wm82.a1.v1`) utilisées pour annoter automatiquement les SNPs significatifs.
- **Données de test (`data/test_data/`)** :
  - Sous-ensemble léger comprenant uniquement le **chromosome 13** (`4 155` SNPs, ~2,5 Mo) et le phénotype **`SDWi/SDWf`** (ratio de masse sèche aérienne inoculée sur fertilisée). Il permet de valider rapidement l'ensemble du flux de travail en exécutant directement [`Script/test_pipeline.r`](Script/test_pipeline.r).

---

## 2. Outils et configuration de l'environnement

### Installation de R et RStudio

1. **Installer R** (version ≥ 4.0 recommandée ; testé avec **R 4.6.2**) :
   - Téléchargez et installez la version correspondant à votre système d'exploitation (macOS, Windows ou Linux) depuis le CRAN : [https://cran.r-project.org/](https://cran.r-project.org/).
2. **Installer RStudio** (environnement de développement recommandé, optionnel si vous utilisez le terminal ou VS Code) :
   - Téléchargez **RStudio Desktop** gratuitement depuis Posit : [https://posit.co/download/rstudio-desktop/](https://posit.co/download/rstudio-desktop/).

### Installation de `rMVP` et des dépendances R

Ouvrez R ou RStudio et installez les packages requis par [`Script/Pipeline.r`](Script/Pipeline.r) :

```r
# Packages requis par Script/Pipeline.r
install.packages(c("rMVP", "ggplot2", "ggrepel"))

# Dépendances complémentaires utiles pour la manipulation de tableaux (optionnelles)
install.packages(c("data.table", "dplyr"))
```

Vérifiez l'installation :

```r
packageVersion("rMVP")     # Testé avec 1.4.6
packageVersion("ggplot2")  # Testé avec 4.0.4
packageVersion("ggrepel")
```

---

## 3. Prétraitement des données

Le script [`Script/Pipeline.r`](Script/Pipeline.r) automatise toutes les étapes de prétraitement avant l'analyse GWAS :

### 3.1 Formatage des fichiers de génotype et de phénotype

1. **Harmonisation des identifiants d'échantillons (`Sample`)** :
   - Dans `data/Phenotype_African.txt`, 263 des 281 lignées portent le préfixe `TGx ` (ex. `TGx 1951-9F`), absent du fichier HapMap (`1951-9F`).
   - Sans nettoyage, `MVP.Data()` ne détecte que **18 individus communs**. Le script retire ce préfixe avec `sub("^TGx ", "", trimws(pheno$Sample))`, permettant d'apparier **281 / 281 individus**.
2. **Normalisation des noms de colonnes** :
   - Les colonnes contenant des espaces ou `/` (ex. `SDWi/SDWf`, `NDW/SDW ratio`) sont normalisées avec `make.names()` (ex. `SDWi.SDWf`, `NDW.SDW.ratio`), et les fichiers tabulés `rMVP` sont systématiquement lus avec `sep = "\t"`.
3. **Conversion au format `rMVP`** :
   - `MVP.Data(fileHMP = ..., filePhe = ..., out = "./output/mvp_hmp", sep.phe = "\t", SNP.impute = "Major")` convertit le HapMap en matrice mémoire partagée (`big.matrix` : `.geno.bin`, `.geno.desc`, `.geno.ind`, `.geno.map`) et aligne les phénotypes (`.phe`).

### 3.2 Contrôle de qualité (QC)

- **Données manquantes (`NA`)** :
  - Avant conversion, les SNPs présentant plus de **10 % de génotypes manquants** (`N`, `NN`, `NA`) sont filtrés (`max_missing <- 0.10`), puis les valeurs manquantes résiduelles éventuelles sont imputées par l'allèle majeur (`SNP.impute = "Major"`).
  - Les individus sans valeur phénotypique pour le trait analysé (`SDWi.SDWf`) sont automatiquement exclus par `MVP()` (`259 / 298` individus conservés).
- **Filtrage MAF < 0,05** :
  - `MVP(..., maf = 0.05)` calcule la fréquence de l'allèle mineur (MAF) sur les individus retenus et élimine tous les SNPs avec **`MAF < 0,05`** (`41 972` SNPs filtrés, **`36 481` SNPs** conservés sur 78 453).

### 3.3 Génération des covariables (matrice de parenté et ACP)

- **Matrice de parenté génomique (Kinship / GRM)** : calculée selon la méthode de VanRaden (`K <- MVP.K.VanRaden(genotype)`).
- **ACP (PCA) et choix du nombre de PCs** :
  - Les valeurs propres de `K` (`eigen(K, only.values = TRUE)$values`) permettent de tracer un *scree plot* des 15 premières composantes ([`results/PCA_scree_plot.png`](results/PCA_scree_plot.png)).
  - Le coude observé autour de **5 composantes principales** guide le paramètre `nPC.GLM = 5` utilisé pour corriger la structure de population dans le modèle GWAS.

---

## 4. Exécution de l'analyse GWAS avec `rMVP`

### Étape 1 — Cloner le dépôt et se placer à la racine

```sh
git clone https://github.com/OliV-cell/Devoir_3_BVG7003.git
cd Devoir_3_BVG7003
```

### Étape 2 — Exécuter le pipeline

- **Analyse complète sur les 20 chromosomes** :

```sh
Rscript Script/Pipeline.r
```

- **Test rapide sur les données de test (Chromosome 13)** :

```sh
Rscript Script/test_pipeline.r
```

- **Exécution interactive dans RStudio** : vérifiez que votre répertoire de travail est bien la racine `Devoir_3_BVG7003/` (`getwd()` / `setwd(...)`), puis exécutez `source("Script/Pipeline.r")`.

### Étape 3 — Chargement des données et modèle GWAS dans `rMVP`

Le script charge les données préparées (`attach.big.matrix()`, `read.table(..., sep = "\t")`), puis lance **`MVP()`** avec le modèle linéaire général (**GLM**) incluant **5 PCs** et le filtre **MAF ≥ 0,05** :

```r
results <- MVP(
  phe = phenotype[, c("Taxa", trait)],
  geno = genotype,
  map = map,
  method = c("GLM"),
  nPC.GLM = 5,         # 5 composantes principales (structure de population)
  maf = 0.05,          # Filtrage des SNPs avec MAF < 0.05
  threshold = 0.05,
  file.output = FALSE
)
```

Le script calcule ensuite le facteur d'inflation génomique ($\lambda_{\text{GC}}$), annote automatiquement chaque SNP significatif (`P.value < 0.05 / N_SNP`) avec le fichier GFF3 *Glycine max* Wm82.a1.v1, puis génère le QQ-plot, le diagramme de Manhattan standard (`MVP.Report()`) et le diagramme de Manhattan annoté (`ggplot2` + `ggrepel`).

### Choix du modèle : pourquoi GLM plutôt que MLM ?

Dans ce pipeline, nous avons retenu le modèle **GLM avec 5 PCs** plutôt que le modèle mixte **MLM** (PCs + matrice de parenté `K` en effet aléatoire) pour trois raisons :

1. **Simplicité et reproductibilité pédagogique** : le modèle GLM corrigé par 5 composantes principales prend déjà en compte la structure de population majeure tout en gardant un script court, rapide et facile à reproduire étape par étape.
2. **Compromis puissance statistique / conservatisme** : le modèle MLM est plus conservateur (il abaisse $\lambda_{\text{GC}}$ vers $\approx 0{,}96$, mais réduit légèrement la puissance de détection et fait passer un 3e locus sur le chromosome 13 juste sous le seuil strict de Bonferroni). Le GLM + 5 PCs conserve davantage de puissance pour détecter les signaux d'association.
3. **Transparence et extensibilité** : la légère inflation résiduelle du GLM ($\lambda_{\text{GC}} \approx 1{,}23$) est documentée dans l'interprétation du QQ-plot (Section 6.2), et les utilisateurs souhaitant un contrôle plus strict de l'apparentement cryptique peuvent facilement passer au MLM en remplaçant `method = c("GLM"), nPC.GLM = 5` par `method = c("MLM"), K = K, nPC.MLM = 5` dans `MVP()`.

---

## 5. Résultats attendus

Les fichiers de sortie de référence sont stockés dans [`results/`](results/) (les fichiers intermédiaires volumineux sont placés dans `output/`, ignoré par Git).

### Sélection du nombre de PCs (Scree Plot)

![Scree plot](results/PCA_scree_plot.png)

### Diagramme de Manhattan annoté et QQ-plot (GLM)

**Diagramme de Manhattan GLM annoté (`SDWi.SDWf`, seuil de Bonferroni $= 0{,}05 / 36\,481 = 1{,}37 \times 10^{-6}$)** :

![Manhattan plot GLM annoté](results/Manhattan_SDWi.SDWf_GLM_annotated.png)

*(Le diagramme de Manhattan standard généré par `rMVP` est également disponible dans [`results/P.value.Rectangular-Manhattan.SDWi.SDWf_GLM.jpg`](results/P.value.Rectangular-Manhattan.SDWi.SDWf_GLM.jpg).)*

**Diagramme QQ (`SDWi.SDWf`, modèle GLM)** :

![QQ plot GLM](results/P.value.QQplot.SDWi.SDWf_GLM.jpg)

### SNPs significatifs identifiés (`results/Significant_SNPs_SDWi.SDWf.txt`)

Sur le jeu complet (`259` individus, `36 481` SNPs, seuil de Bonferroni $= 1{,}37 \times 10^{-6}$, soit $-\log_{10}(p) = 5{,}86$), **3 SNPs** dépassent le seuil de significativité (leurs annotations GFF3 et fonctions biologiques sont détaillées en Section 6.3) :

| SNP | Chrom | Position (pb) | Allèles (A1/A2) | MAF | Effet | SE | *p*-value (GLM) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`32628970`** | **13** | 32 628 970 | C / A | 0,120 | +0,334 | 0,059 | **$3{,}55 \times 10^{-8}$** |
| **`43822280`** | **3** | 43 822 280 | C / T | 0,054 | +0,333 | 0,061 | **$1{,}23 \times 10^{-7}$** |
| **`20778711`** | **13** | 20 778 711 | T / G | 0,073 | +0,277 | 0,054 | **$5{,}97 \times 10^{-7}$** |

### Résultats du jeu de test (`results/test_run/`)

L'exécution de [`Script/test_pipeline.r`](Script/test_pipeline.r) sur le chromosome 13 uniquement (`259` individus, `1 901` SNPs après filtre MAF ≥ 0,05, seuil de Bonferroni $= 2{,}63 \times 10^{-5}$, $\lambda_{\text{GC}} = 1{,}218$) reproduit l'ensemble du flux de travail en quelques secondes sans écraser les sorties principales.  
Les graphiques de référence ([Manhattan annoté](results/test_run/Manhattan_SDWi.SDWf_GLM_test_annotated.png), [QQ-plot](results/test_run/P.value.QQplot.SDWi.SDWf_GLM_test.jpg)) et les 3 SNPs significatifs annotés (`Glyma13g29780`, `Glyma13g16924`, `Glyma13g16610` dans [`Significant_SNPs_SDWi.SDWf.txt`](results/test_run/Significant_SNPs_SDWi.SDWf.txt)) confirment la détection des loci majeurs du chromosome 13.

---

## 6. Interprétation des résultats

### 6.1 Identifier les SNPs significatifs à partir du diagramme de Manhattan

- **Lecture des axes** : chaque point représente un SNP positionné le long des 20 chromosomes du soya (axe horizontal), avec sa significativité statistique $-\log_{10}(p)$ sur l'axe vertical. Plus un point est élevé, plus la *p*-value est faible et l'association avec le ratio `SDWi/SDWf` est forte.
- **Seuil de Bonferroni** : la ligne pointillée rouge correspond au seuil conservateur de Bonferroni ($\alpha / M = 0{,}05 / 36\,481 = 1{,}37 \times 10^{-6}$, soit $-\log_{10}(p) \approx 5{,}86$), qui contrôle le taux de faux positifs lié aux tests multiples.
- **Loci détectés** : trois signaux dépassent nettement ce seuil sur les **chromosomes 13 (`32,63 Mb` et `20,78 Mb`)** et **3 (`43,82 Mb`)**, avec des effets estimés positifs ($+0{,}28$ à $+0{,}33$) sur le trait `SDWi/SDWf`.

### 6.2 Enseignements tirés du diagramme QQ (inflation génomique et correction des *p*-values)

- **Principe** : le diagramme QQ (*Quantile-Quantile*) compare la distribution des $-\log_{10}(p)$ observés à celle attendue sous l'hypothèse nulle d'absence d'association (droite rouge $y = x$, entourée de son intervalle de confiance à 95 %).
- **Contrôle de la structure et inflation résiduelle ($\lambda_{\text{GC}}$)** : l'ajout des **5 PCs** dans le modèle GLM corrige l'essentiel de la structure de population, mais le facteur d'inflation génomique calculé reste légèrement supérieur à 1 (**$\lambda_{\text{GC}} \approx 1{,}23$**), ce qui se traduit par un léger décalage au-dessus de la diagonale dans la partie intermédiaire de la courbe. Cette inflation modérée reflète l'apparentement cryptique entre lignées africaines (qu'un modèle mixte `MLM` intégrant la matrice de parenté `K` peut réduire davantage si l'on souhaite un contrôle plus strict).
- **Signaux réels** : le fort décrochage vers le haut à l'extrémité supérieure droite du QQ-plot (au-delà de $-\log_{10}(p)_{\text{attendu}} \approx 3{,}5$) confirme la présence de signaux d'association marqués sur les chromosomes 13 et 3.

### 6.3 Relier les loci significatifs aux gènes candidats (Bonus)

L'étape 4 de [`Script/Pipeline.r`](Script/Pipeline.r) relie directement chaque SNP significatif aux annotations du génome de référence *Glycine max* (`data/glyma.Wm82.gnm1.ann1.DvBy.gene_models_main.gff3.gz`) et identifie trois gènes candidats (tous situés à `Distance_bp = 0`, c'est-à-dire à l'intérieur même du gène annoté) biologiquement cohérents avec la fixation symbiotique de l'azote et la croissance aérienne (`SDWi/SDWf`) :

1. **`Glyma13g29780` (Chr 13, SNP `32628970`, $p = 3{,}55 \times 10^{-8}$)** — *U-box domain-containing protein 17-like* : protéine à activité ubiquitine ligase E3 (domaines RING/FYVE/PHD et Armadillo). Les protéines U-box / ubiquitine ligases E3 jouent un rôle clé chez les légumineuses dans la régulation des récepteurs de signalisation symbiotique (facteurs Nod), l'infection par *Bradyrhizobium* et l'organogenèse des nodules.
2. **`Glyma03g37030` (Chr 3, SNP `43822280`, $p = 1{,}23 \times 10^{-7}$)** — *Autophagy-related protein 18b isoform X1* : gène impliqué dans l'autophagie cellulaire, processus essentiel pour le recyclage et la remobilisation de l'azote vers les parties aériennes ainsi que pour l'homéostasie des nodules fixateurs d'azote.
3. **`Glyma13g16924` (Chr 13, SNP `20778711`, $p = 5{,}97 \times 10^{-7}$)** — *Growth-regulating factor 5* (GRF5) : facteur de transcription nucléaire (domaines WRC et QLQ) directement impliqué dans la régulation de la prolifération cellulaire, de la taille des feuilles et de l'accumulation de biomasse aérienne (`SDW`).

Pour approfondir la validation fonctionnelle, ces identifiants (`Glyma13g29780`, `Glyma03g37030`, `Glyma13g16924`) peuvent être croisés sur [**SoyBase**](https://www.soybase.org/) et [**Phytozome**](https://phytozome-next.jgi.doe.gov/) ainsi qu'avec les QTL publiés dans Torkamaneh et al. (2020).

---

## 7. Dépannage (Troubleshooting)

| Symptôme / Erreur | Cause probable | Solution |
| :--- | :--- | :--- |
| `cannot open file './data/Phenotype_African.txt': No such file or directory` | R n'est pas lancé depuis la racine du dépôt (`Devoir_3_BVG7003/`). | Exécutez `cd Devoir_3_BVG7003` (terminal) ou `setwd(".../Devoir_3_BVG7003")` (R). |
| `there is no package called 'ggrepel'` | Package `ggrepel` non installé. | Exécutez `install.packages("ggrepel")` dans R. |
| Seulement `18 common individuals` dans `MVP.Data()` | Préfixe `TGx ` non retiré des identifiants de `Phenotype_African.txt`. | Utilisez [`Script/Pipeline.r`](Script/Pipeline.r) qui applique automatiquement `sub("^TGx ", "", ...)`. |
| Erreur de lecture sur `mvp_hmp.phe` (`more columns than column names`) | Espaces dans `NDW/SDW ratio` / `NDW/RDW ratio` lus sans `sep = "\t"`. | `Script/Pipeline.r` normalise les en-têtes (`make.names()`) et lit avec `sep = "\t"`. |
| `NA is not allowed in genotype` lors du calcul de parenté / ACP | Génotypes manquants non imputés dans la `big.matrix`. | Conservez `SNP.impute = "Major"` dans `MVP.Data()`. |