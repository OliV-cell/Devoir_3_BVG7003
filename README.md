# Devoir 3 — BVG-7003 : Pipeline d'analyse GWAS avec `rMVP`

## Vue d'ensemble du projet

Ce dépôt contient un pipeline bio-informatique reproductible en **R** basé sur le package **`rMVP`** pour réaliser une étude d'association pangénomique (**GWAS**, *Genome-Wide Association Study*) à partir de données de génotypage SNP au format HapMap et de mesures phénotypiques quantitatives.

### Objectifs principaux

1. **Prétraitement et formatage des données** : aligner les identifiants d'échantillons et normaliser les fichiers de génotype (HapMap) et de phénotype pour leur conversion au format `rMVP` (`big.matrix`).
2. **Contrôle de qualité (QC)** : gérer les données manquantes (génotypiques et phénotypiques) et filtrer les marqueurs avec une fréquence de l'allèle mineur faible (`MAF < 0,05`).
3. **Génération des covariables** : calculer la matrice de parenté (*Kinship / GRM*) et réaliser une analyse en composantes principales (**ACP / PCA**) pour corriger la structure de population.
4. **Analyse GWAS et visualisation** : exécuter le modèle d'association (`GLM`, extensible à `MLM` / `FarmCPU`), exporter les résultats tabulés et produire les graphiques **QQ-plot** et **Manhattan plot** avec le seuil de Bonferroni (`0,05 / N_SNP`).

### Structure du dépôt

```text
Devoir_3_BVG7003/
├── README.md                          # Documentation générale et guide de reproduction
├── .gitignore                         # Fichiers ignorés par Git (.DS_Store)
├── Script/
│   └── Pipeline.r                     # Script principal du pipeline GWAS (rMVP)
└── data/
    ├── African_SNPs.hmp.txt           # Génotypes SNP au format HapMap (78 453 SNP, 298 individus, 20 chromosomes)
    ├── Phenotype_African.txt          # Données phénotypiques tabulées (281 lignées, 9 traits)
    └── African_GWAS_MSS.txt           # Tableau combiné phénotypes / sous-ensemble de SNP de référence
```

### Description des données d'entrée

- **`data/African_SNPs.hmp.txt`** : fichier HapMap tabulé comprenant les 11 colonnes standard de métadonnées (`rs#`, `alleles`, `chrom`, `pos`, `strand`, etc.) suivies de **298 colonnes d'échantillons** et **78 453 marqueurs SNP** répartis sur les chromosomes `1` à `20`.
- **`data/Phenotype_African.txt`** : fichier tabulé contenant **281 individus** (`Sample`) et **9 variables phénotypiques** : `SDW`, `RDW`, `NDW/SDW ratio`, `NN`, `NDW`, `SDWi/SDWf`, `RDWi/RDWf`, `nNDW`, `NDW/RDW ratio` (avec certaines valeurs manquantes `NA` selon les traits).

---

## Prérequis et dépendances

- **R** (version ≥ 4.0 ; testé avec **R 4.6.2**)
- **RStudio** ou **VS Code** (optionnel, pour une exécution interactive)
- Packages R requis :
  - `rMVP` (testé avec la version `1.4.6`)
  - `ggplot2` (testé avec la version `4.0.4`)

Installation des packages dans R :

```r
install.packages(c("rMVP", "ggplot2"))
```

---

## Instructions étape par étape pour reproduire l'analyse

> **Important :** Toutes les commandes utilisent des **chemins relatifs** (`./data/...`). Exécutez toujours le script depuis la **racine du dépôt** (`Devoir_3_BVG7003/`) afin d'éviter l'erreur `cannot open file './data/Phenotype_African.txt': No such file or directory`.

### Étape 1 — Cloner le dépôt et se placer à la racine

```sh
git clone https://github.com/OliV-cell/Devoir_3_BVG7003.git
cd Devoir_3_BVG7003
```

### Étape 2 — Vérifier le répertoire de travail dans R (si exécution interactive)

Si vous exécutez `Script/Pipeline.r` depuis RStudio ou VS Code, vérifiez que R pointe bien vers la racine du projet :

```r
getwd()
# Si ce n'est pas le dossier Devoir_3_BVG7003, exécutez :
setwd("chemin/vers/Devoir_3_BVG7003")
```

### Étape 3 — Formatage des fichiers de génotype et de phénotype

Avant d'appeler `MVP.Data()`, deux points de formatage doivent être pris en compte pour ce jeu de données :

1. **Harmonisation des identifiants d'échantillons** : dans `data/Phenotype_African.txt`, la majorité des noms de lignées débutent par le préfixe `TGx ` (ex. `TGx 1951-9F`), alors que `data/African_SNPs.hmp.txt` utilise les noms sans préfixe (`1951-9F`).
   - Sans retrait de `^TGx `, seuls **18 individus** correspondent entre les deux fichiers.
   - Après nettoyage (`sub("^TGx\\s+", "", pheno$Sample)`), l'ensemble des **281 individus phénotypés** correspond au fichier HapMap.
2. **Normalisation des en-têtes et lecture tabulée** : les colonnes `NDW/SDW ratio` et `NDW/RDW ratio` contiennent des espaces. Il est recommandé de nettoyer les noms de colonnes avec `make.names()` et de toujours lire `mvp_hmp.phe` et `mvp_hmp.geno.map` avec `sep = "\t"`.
3. **Conversion au format `rMVP`** : `MVP.Data(fileHMP = hmp_file, filePhe = pheno_file, out = "mvp_hmp")` génère les fichiers indexés :
   - `mvp_hmp.geno.bin` et `mvp_hmp.geno.desc` (matrice de génotypes `big.matrix`)
   - `mvp_hmp.geno.ind` (liste ordonnée des individus)
   - `mvp_hmp.geno.map` (carte génomique des SNP)
   - `mvp_hmp.phe` (phénotypes alignés sur `mvp_hmp.geno.ind`)

### Étape 4 — Contrôle de qualité (QC) et génération des covariables

Dans `Script/Pipeline.r`, les sections de QC et d'ACP préparent les données avant l'appel à `MVP()` :

1. **Données manquantes** :
   - Vérifier le taux de valeurs manquantes (`NA`) par individu et par SNP (ex. seuil maximal `<= 10 %`), puis imputer les génotypes manquants résiduels par l'allèle majeur (`SNP.impute = "Major"` ou `MVP.Data.impute()`).
   - Vérifier les `NA` phénotypiques pour le trait analysé (`MVP()` utilise la 2e colonne du tableau `phe` transmis et écarte automatiquement les individus à `NA` pour ce trait).
2. **Filtrage MAF < 0,05** :
   - Calculer la fréquence de l'allèle mineur (MAF) sur les individus retenus et filtrer la matrice `big.matrix` (`deepcopy()`) ainsi que la carte `map` pour ne conserver que les SNP avec `MAF >= 0,05` (sur les 281 individus phénotypés, **35 944 SNP** sur 78 453 passent ce seuil).
   - Passer également `maf = 0.05` dans `MVP()` pour assurer la cohérence si des individus sont exclus pour `NA` phénotypiques.
3. **Matrice de parenté et ACP optimale** :
   - Calculer la matrice de parenté de VanRaden avec `K <- MVP.K.VanRaden(...)`.
   - Extraire les composantes principales (`eigen(K, symmetric = TRUE)` ou `MVP.PCA()`), tracer le *scree plot* avec `ggplot2` pour choisir le nombre optimal de PCs (ex. méthode du coude, environ 3 à 5 PCs sur ce jeu de données), puis fournir les covariables retenues à `MVP()` (`CV.GLM` ou `nPC.GLM`).

### Étape 5 — Lancer le pipeline complet

Depuis la racine du dépôt :

```sh
Rscript Script/Pipeline.r
```

Ou dans R / RStudio (depuis la racine du projet) :

```r
source("Script/Pipeline.r")
```

### Étape 6 — Vérifier les fichiers de sortie

À l'issue de l'exécution dans le répertoire de travail, le pipeline génère :

- **Fichiers prétraités `rMVP`** : `mvp_hmp.geno.bin`, `mvp_hmp.geno.desc`, `mvp_hmp.geno.ind`, `mvp_hmp.geno.map`, `mvp_hmp.phe`
- **Résultats GWAS** :
  - `Test_GWAS_results.txt` (tableau tabulé combinant les informations SNP `SNP`, `CHROM`, `POS`, etc., avec `Effect`, `SE` et `P.value`)
  - Fichiers CSV de résultats et journaux générés par `MVP()`
- **Visualisations** :
  - **QQ-plot** et **Manhattan plot** produits par `MVP.Report()` avec le seuil de significativité de Bonferroni (`0.05 / nrow(vis_data)`), ainsi que les graphiques générés par `MVP()`.

---

## Dépannage (Troubleshooting)

| Symptôme / Erreur | Cause probable | Solution |
| --- | --- | --- |
| `cannot open file './data/Phenotype_African.txt': No such file or directory` | R n'est pas lancé depuis la racine du dépôt (`Devoir_3_BVG7003/`). | Vérifiez `getwd()` et placez-vous dans `Devoir_3_BVG7003/` (`setwd(...)` ou `cd Devoir_3_BVG7003`). |
| Seulement `18 common individuals` détectés dans `MVP.Data()` | Préfixe `TGx ` présent dans `Phenotype_African.txt` mais absent dans `African_SNPs.hmp.txt`. | Nettoyez la colonne `Sample` avec `sub("^TGx\\s+", "", pheno$Sample)` avant `MVP.Data()`. |
| Erreur de lecture sur `mvp_hmp.phe` (`more columns than column names`) | Espaces dans `NDW/SDW ratio` et `NDW/RDW ratio` combinés à `read.table(..., header = TRUE)` sans `sep = "\t"`. | Normalisez les noms de colonnes avec `make.names()` et lisez avec `sep = "\t"`. |
| `NA is not allowed in genotype` lors du calcul de parenté / ACP | Des génotypes manquants subsistent dans la `big.matrix`. | Activez `SNP.impute = "Major"` dans `MVP.Data()` ou exécutez `MVP.Data.impute()`. |
