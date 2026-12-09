# Devoir 3 — BVG-7003 : Guide et Pipeline d'analyse GWAS avec `rMVP`

## 1. Vue d'ensemble du projet et source des données

Ce dépôt GitHub présente un guide complet et un pipeline **R** reproductible basé sur le package **`rMVP`** pour réaliser une étude d'association pangénomique (**GWAS**, *Genome-Wide Association Study*) sur la fixation symbiotique de l'azote chez le soya africain (*Glycine max*), de l'installation des outils jusqu'à l'interprétation biologique des résultats.

### Source des données

- **Article de référence** : Torkamaneh D., Chalifour F.-P., Beauchamp C. J., Agrama H., Boahen S., Maaroufi H., Rajcan I., & Belzile F. (2020). *Genome-wide association analyses reveal the genetic basis of biomass accumulation under symbiotic nitrogen fixation in African soybean*. **Theoretical and Applied Genetics**, 133, 665–676. DOI : [10.1007/s00122-019-03499-7](https://doi.org/10.1007/s00122-019-03499-7).
- **Jeu de données** : fichiers de génotypage SNP (HapMap) et de phénotypage issus du jeu de données Figshare associé à l'étude.

### Structure du dépôt

```text
Devoir_3_BVG7003/
├── README.md                                                                 # Guide complet étape par étape et interprétation
├── .gitignore                                                                # Ignore les fichiers temporaires (output/, *.log, .DS_Store)
├── Script/
│   └── Pipeline.r                                                            # Script R complet (prétraitement, QC, ACP/Kinship, GWAS, graphiques)
├── data/
│   ├── African_SNPs.hmp.txt                                                  # Jeu complet : 78 453 SNPs, 298 individus, 20 chromosomes
│   ├── Phenotype_African.txt                                                 # Jeu complet : 281 lignées, 9 traits phénotypiques
│   ├── African_GWAS_MSS.txt                                                  # Tableau de référence combiné phénotypes / SNPs sélectionnés
│   └── test_data/                                                            # Sous-ensemble léger pour tester rapidement le pipeline (~2 s)
│       ├── African_SNPs_chr13.hmp.txt                                        # Chromosome 13 uniquement (4 155 SNPs, 298 individus, ~2,5 Mo)
│       └── Phenotype_SDWi_SDWf_test.txt                                      # Trait unique SDWi/SDWf (281 lignées)
└── results/                                                                  # Fichiers de sortie de référence (jeu complet)
    ├── PCA_scree_plot.png                                                    # Scree plot pour le choix optimal des PCs
    ├── PCA_PC1_PC2.png                                                       # Structure de population (PC1 vs PC2)
    ├── SDWi.SDWf_MLM.Rectangular-Manhattan.SDWi.SDWf_MLM.jpg                 # Diagramme de Manhattan (MLM)
    ├── SDWi.SDWf_GLM.SDWi.SDWf_MLM.Multraits-QQplot.SDWi.SDWf_GLM_vs_MLM.jpg # Diagramme QQ comparatif (GLM vs MLM)
    ├── SDWi.SDWf_GLM.SDWi.SDWf_MLM.Multracks-QQplot.SDWi.SDWf_GLM_vs_MLM.jpg # Diagramme QQ multi-pistes (GLM vs MLM)
    ├── Significant_SNPs_SDWi.SDWf.txt                                        # SNPs significatifs (< seuil de Bonferroni)
    └── test_run/                                                             # Résultats de référence pour le jeu de test (--test, Chr 13)
```

### Données d'entrée et données de test

- **Jeu de données complet (`data/`)** :
  - `data/African_SNPs.hmp.txt` : format HapMap standard (11 colonnes de métadonnées + **298 individus** × **78 453 SNPs** sur 20 chromosomes).
  - `data/Phenotype_African.txt` : tableau tabulé de **281 lignées** (`Sample`) et **9 traits** : `SDW`, `RDW`, `NDW/SDW ratio`, `NN`, `NDW`, `SDWi/SDWf`, `RDWi/RDWf`, `nNDW`, `NDW/RDW ratio`.
- **Données de test (`data/test_data/`)** :
  - Sous-ensemble léger comprenant uniquement le **chromosome 13** (`4 155` SNPs, ~2,5 Mo) et le phénotype **`SDWi/SDWf`** (ratio de biomasse aérienne sèche inoculée / fertilisée, directement lié à l'efficacité de la fixation symbiotique de l'azote). Il permet de valider l'ensemble du flux de travail en quelques secondes avec `Rscript Script/Pipeline.r --test`.

---

## 2. Outils et configuration de l'environnement

### Installation de R et RStudio

1. **Installer R** (version ≥ 4.0 recommandée ; testé avec **R 4.6.2**) :
   - Téléchargez et installez la version correspondant à votre système d'exploitation (macOS, Windows ou Linux) depuis le CRAN : [https://cran.r-project.org/](https://cran.r-project.org/).
2. **Installer RStudio** (environnement de développement recommandé, optionnel si vous utilisez le terminal ou VS Code) :
   - Téléchargez **RStudio Desktop** gratuitement depuis Posit : [https://posit.co/download/rstudio-desktop/](https://posit.co/download/rstudio-desktop/).

### Installation de `rMVP` et des dépendances R

Ouvrez R ou RStudio et exécutez :

```r
# Packages principaux utilisés par Script/Pipeline.r
install.packages(c("rMVP", "ggplot2"))

# Dépendances complémentaires utiles pour la manipulation de tableaux (optionnelles)
install.packages(c("data.table", "dplyr"))
```

Vérifiez l'installation :

```r
packageVersion("rMVP")     # Testé avec 1.4.6
packageVersion("ggplot2")  # Testé avec 4.0.4
```

---

## 3. Prétraitement des données

Le script [`Script/Pipeline.r`](Script/Pipeline.r) automatise les trois étapes de prétraitement avant l'analyse GWAS :

### 3.1 Formatage des fichiers de génotype et de phénotype

1. **Harmonisation des identifiants d'échantillons (`Sample`)** :
   - Dans `data/Phenotype_African.txt`, 263 des 281 lignées portent le préfixe `TGx ` (ex. `TGx 1951-9F`), absent du fichier HapMap (`1951-9F`).
   - Sans nettoyage, `MVP.Data()` ne détecte que **18 individus communs**. Le script retire automatiquement ce préfixe avec `sub("^TGx[[:space:]]+", "", trimws(pheno_clean$Sample))`, ce qui permet d'apparier **281 / 281 individus**.
2. **Normalisation des noms de colonnes** :
   - Les colonnes contenant des espaces ou `/` (ex. `SDWi/SDWf`, `NDW/SDW ratio`) sont normalisées avec `make.names()` (ex. `SDWi.SDWf`, `NDW.SDW.ratio`), et les fichiers tabulés `rMVP` sont systématiquement lus avec `sep = "\t"`.
3. **Conversion au format `rMVP`** :
   - `MVP.Data(fileHMP = ..., filePhe = ..., out = ..., sep.phe = "\t", SNP.impute = "Major")` convertit le HapMap en matrice binaire mémoire partagée (`big.matrix` : `.geno.bin`, `.geno.desc`, `.geno.ind`, `.geno.map`) et aligne les phénotypes (`.phe`).

### 3.2 Contrôle de qualité (QC)

- **Données manquantes (`NA`)** :
  - Les SNPs ayant plus de **10 % de génotypes manquants** (`N`, `NN`, `NA`) sont filtrés avant conversion, et toute valeur manquante résiduelle est imputée par l'allèle majeur (`SNP.impute = "Major"`).
  - Les individus sans valeur phénotypique pour le trait analysé (`SDWi.SDWf`) ou avec > 10 % de génotypes manquants sont exclus (`259 / 298` individus retenus pour `SDWi.SDWf`).
- **Filtrage MAF < 0,05** :
  - La fréquence de l'allèle mineur (MAF) est calculée sur les individus retenus et seuls les SNPs avec **`MAF >= 0,05`** sont conservés dans une `big.matrix` filtrée (`deepcopy()`) :
    - **Jeu complet** : **36 481 SNPs** conservés sur 78 453.
    - **Jeu de test (Chr 13)** : **1 901 SNPs** conservés sur 4 155.

### 3.3 Génération des covariables (matrice de parenté et ACP)

- **Matrice de parenté génomique (Kinship / GRM)** : calculée selon la méthode de VanRaden (`K <- MVP.K.VanRaden(genotype_qc)`) uniquement sur les SNPs ayant passé le contrôle de qualité.
- **ACP (PCA) et sélection automatique du nombre optimal de PCs** :
  - Les valeurs et vecteurs propres de `K` sont extraits (`eigen(K, symmetric = TRUE)`).
  - Le nombre optimal de composantes principales est déterminé automatiquement par la **méthode du coude** (*scree elbow*) : **5 PCs** (expliquant **35,09 %** de la variance cumulée sur le jeu complet).
  - Deux graphiques diagnostiques sont enregistrés automatiquement : `PCA_scree_plot.png` et `PCA_PC1_PC2.png`.

---

## 4. Exécution de l'analyse GWAS avec `rMVP`

### Étape 1 — Cloner le dépôt et se placer à la racine

```sh
git clone https://github.com/OliV-cell/Devoir_3_BVG7003.git
cd Devoir_3_BVG7003
```

### Étape 2 — Exécuter le pipeline

- **Test rapide sur les données de test (Chromosome 13, ~2 secondes)** :

```sh
Rscript Script/Pipeline.r --test
```

- **Analyse complète sur les 20 chromosomes (~10 secondes)** :

```sh
Rscript Script/Pipeline.r
```

- **Exécution interactive dans RStudio** : vérifiez que votre répertoire de travail est bien la racine `Devoir_3_BVG7003/` (`getwd()` / `setwd(...)`), puis exécutez `source("Script/Pipeline.r")`.

### Étape 3 — Modèles GWAS exécutés dans `rMVP`

Le script charge les données filtrées (`attach.big.matrix()`, `read.table(..., sep = "\t")`), puis lance **`MVP()`** en comparant deux modèles complémentaires sur le trait `SDWi.SDWf` :

```r
results <- MVP(
  phe = phenotype_qc,
  geno = genotype_qc,
  map = map_qc,
  K = K,                     # Matrice de parenté (VanRaden) pour MLM
  CV.GLM = PC_cov,           # 5 composantes principales (structure de population)
  CV.MLM = PC_cov,
  nPC.GLM = NULL,            # NULL car les PCs sont déjà passés via CV.GLM / CV.MLM
  nPC.MLM = NULL,
  method = c("GLM", "MLM"),  # Comparaison GLM (PCs seuls) vs MLM (PCs + Kinship)
  maf = 0.05,
  threshold = 0.05,
  file.output = FALSE
)
```

Les fichiers intermédiaires volumineux sont placés dans `output/` (ignoré par Git), tandis que les figures et tableaux de référence sont sauvegardés dans `results/` (ou `results/test_run/` en mode `--test`).

---

## 5. Résultats attendus

Les résultats de référence générés par le pipeline sont inclus dans [`results/`](results/) (jeu complet) et [`results/test_run/`](results/test_run/) (jeu de test Chr 13).

### Structure de population et sélection des PCs

| Scree Plot (choix du nombre optimal de PCs) | Structure de population (PC1 vs PC2) |
| :---: | :---: |
| ![Scree plot](results/PCA_scree_plot.png) | ![PCA PC1 vs PC2](results/PCA_PC1_PC2.png) |

### Diagramme de Manhattan (MLM) et QQ-plot comparatif (GLM vs MLM)

**Diagramme de Manhattan (`SDWi.SDWf`, modèle MLM, seuil de Bonferroni $= 0{,}05 / 36\,481 = 1{,}37 \times 10^{-6}$)** :

![Manhattan plot MLM](results/SDWi.SDWf_MLM.Rectangular-Manhattan.SDWi.SDWf_MLM.jpg)

**Diagramme QQ comparatif (`GLM` vs `MLM`)** :

![QQ plot GLM vs MLM](results/SDWi.SDWf_GLM.SDWi.SDWf_MLM.Multraits-QQplot.SDWi.SDWf_GLM_vs_MLM.jpg)

### SNPs significatifs identifiés (`results/Significant_SNPs_SDWi.SDWf.txt`)

Sur le jeu complet (`259` individus, `36 481` SNPs, seuil de Bonferroni $= 1{,}371 \times 10^{-6}$, soit $-\log_{10}(p) = 5{,}86$), **3 SNPs** dépassent le seuil en GLM dont **2 SNPs** demeurent significatifs après correction par la matrice de parenté en MLM :

| SNP | Chrom | Position (pb) | Allèles (A1/A2) | MAF | Effet (MLM) | SE (MLM) | *p*-value (GLM) | *p*-value (MLM) | Significatif MLM |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`32628970`** | **13** | 32 628 970 | C / A | 0,120 | +0,343 | 0,063 | $3{,}55 \times 10^{-8}$ | **$1{,}23 \times 10^{-7}$** | Oui |
| **`43822280`** | **3** | 43 822 280 | C / T | 0,054 | +0,338 | 0,065 | $1{,}23 \times 10^{-7}$ | **$3{,}91 \times 10^{-7}$** | Oui |
| `20778711` | 13 | 20 778 711 | T / G | 0,073 | +0,279 | 0,057 | $5{,}97 \times 10^{-7}$ | $1{,}55 \times 10^{-6}$ | Suggestif (GLM seul) |

> En mode test (`Rscript Script/Pipeline.r --test`, chromosome 13 uniquement, `1 901` SNPs, seuil de Bonferroni $= 2{,}63 \times 10^{-5}$), les deux loci du chromosome 13 (`32628970` et `20778711`) sont également détectés de manière significative en GLM et MLM (voir [`results/test_run/Significant_SNPs_SDWi.SDWf.txt`](results/test_run/Significant_SNPs_SDWi.SDWf.txt)).

---

## 6. Interprétation des résultats

### 6.1 Identifier les SNPs significatifs à partir du diagramme de Manhattan

- **Lecture des axes** : chaque point représente un SNP positionné le long des 20 chromosomes du soya (axe horizontal), avec sa significativité statistique $-\log_{10}(p)$ sur l'axe vertical. Plus un point est haut, plus la *p*-value est faible et l'association avec le trait `SDWi/SDWf` est forte.
- **Seuil de significativité (Bonferroni)** : la ligne pointillée rouge correspond au seuil conservateur de Bonferroni ($\alpha / M = 0{,}05 / 36\,481 = 1{,}37 \times 10^{-6}$, soit $-\log_{10}(p) \approx 5{,}86$), qui contrôle le taux de faux positifs lié aux tests multiples.
- **Loci détectés** : deux signaux majeurs (points rouges amplifiés) dépassent ce seuil en MLM sur les **chromosomes 13 (`32,63 Mb`)** et **3 (`43,82 Mb`)**, accompagnés d'un pic suggestif sur le **chromosome 13 (`20,78 Mb`)**. Les effets estimés positifs ($\approx +0{,}34$) indiquent que l'allèle mineur est associé à un ratio `SDWi/SDWf` plus élevé, c'est-à-dire une meilleure accumulation de biomasse aérienne sous fixation symbiotique de l'azote par rapport à la fertilisation minérale.

### 6.2 Enseignements tirés du diagramme QQ (inflation génomique et correction des *p*-values)

- **Principe** : le diagramme QQ (*Quantile-Quantile*) compare la distribution des $-\log_{10}(p)$ observés à celle attendue sous l'hypothèse nulle d'absence d'association (droite rouge $y = x$, entourée de son intervalle de confiance à 95 %).
- **Contrôle de l'inflation ($\lambda$)** :
  - Sous **GLM** (5 PCs uniquement), la courbe bleue s'élève légèrement au-dessus de la diagonale dès les faibles valeurs attendues, avec un facteur d'inflation génomique **$\lambda_{\text{GLM}} = 1{,}2328$**, signe d'une légère inflation résiduelle due à l'apparentement cryptique entre lignées africaines.
  - Sous **MLM** (5 PCs + matrice de parenté `K`), la courbe jaune suit étroitement la diagonale dans la bande de confiance à 95 % avec **$\lambda_{\text{MLM}} = 1{,}1098$**, nettement plus proche de la valeur idéale ($\lambda \approx 1{,}0$).
- **Signaux réels** : le décrochage net vers le haut uniquement à l'extrémité droite de la courbe MLM (pour $-\log_{10}(p)_{\text{attendu}} > 3{,}5$) confirme que les SNPs significatifs sur les chromosomes 13 et 3 représentent de vrais signaux d'association et non un artefact d'inflation globale.

### 6.3 Relier les loci significatifs aux gènes candidats (Bonus)

Pour passer des SNPs significatifs aux gènes biologiques candidats chez *Glycine max* :

1. **Définir une fenêtre génomique basée sur le déséquilibre de liaison (LD)** : chez le soya (espèce autogame à LD étendu), on explore typiquement une fenêtre de $\pm 100\text{ à }250\text{ kb}$ autour de chaque SNP significatif (`Chr 13 : 32,63 Mb`, `Chr 3 : 43,82 Mb`, `Chr 13 : 20,78 Mb`).
2. **Extraire les gènes annotés dans les bases de référence** : interroger [**SoyBase**](https://www.soybase.org/) ou [**Phytozome**](https://phytozome-next.jgi.doe.gov/) (génome de référence *Glycine max* Wm82.a2.v1 / Wm82.a4.v1) avec les coordonnées chromosomiques des intervalles identifiés.
3. **Prioriser les gènes candidats biologiquement pertinents** : filtrer les gènes annotés pour des fonctions liées à la fixation symbiotique de l'azote (signalisation des facteurs Nod / récepteurs LysM, développement des nodules, transporteurs d'azote/acides aminés, métabolisme du carbone/azote, facteurs de transcription associés à la symbiose avec *Bradyrhizobium*) et recouper avec les QTL rapportés dans Torkamaneh et al. (2020).

---

## 7. Dépannage (Troubleshooting)

| Symptôme / Erreur | Cause probable | Solution |
| :--- | :--- | :--- |
| `cannot open file './data/Phenotype_African.txt': No such file or directory` | R n'est pas lancé depuis la racine du dépôt (`Devoir_3_BVG7003/`). | Exécutez `cd Devoir_3_BVG7003` (terminal) ou `setwd(".../Devoir_3_BVG7003")` (R). |
| Seulement `18 common individuals` dans `MVP.Data()` | Préfixe `TGx ` non retiré des identifiants de `Phenotype_African.txt`. | Utilisez [`Script/Pipeline.r`](Script/Pipeline.r) qui applique automatiquement `sub("^TGx[[:space:]]+", "", ...)`. |
| Erreur de lecture sur `mvp_*.phe` (`more columns than column names`) | Espaces dans `NDW/SDW ratio` / `NDW/RDW ratio` lus sans `sep = "\t"`. | `Script/Pipeline.r` normalise les en-têtes (`make.names()`) et lit avec `sep = "\t"`. |
| `NA is not allowed in genotype` lors du calcul de parenté / ACP | Génotypes manquants non imputés dans la `big.matrix`. | Conservez `SNP.impute = "Major"` dans `MVP.Data()`. |
