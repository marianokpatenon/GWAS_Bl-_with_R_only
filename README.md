# GWAS blé 100% R à partir de fichiers PED/MAP

Ce dépôt contient un pipeline **entièrement en R** pour conduire une étude GWAS sur le blé à partir de fichiers génotypiques au format **PED/MAP**. Aucun appel à PLINK n'est nécessaire.

Les fichiers d'entrée fournis dans `data/` sont :

- `ble.ped` : génotypes au format PED, avec 282 lignées.
- `ble.map` : carte SNP au format `CHR SNP CM BP`, avec 715 SNP.
- `phenotype_simulated.txt` : phénotype simulé pour tester le pipeline.

> Important : le phénotype est simulé. Pour une vraie analyse, remplace `data/phenotype_simulated.txt` par tes vraies mesures, en gardant une colonne `Taxa` correspondant exactement aux identifiants du fichier PED.

## Structure du projet

```text
GWAS_ble_R_only_pipeline/
├── data/
│   ├── ble.ped
│   ├── ble.map
│   └── phenotype_simulated.txt
├── scripts/
│   ├── 00_config.R
│   ├── 01_prepare_data_R_only.R
│   ├── 02_run_GWAS_GAPIT_R_only.R
│   └── 03_run_all.R
├── results/
├── figures/
├── docs/
└── README.md
```

## Objectif du pipeline

Le pipeline réalise :

1. lecture des fichiers PED/MAP directement dans R ;
2. conversion des génotypes en dosage additif `0/1/2` ;
3. calcul des taux de données manquantes individus/SNP ;
4. filtrage qualité : individus, SNP, MAF ;
5. imputation des valeurs manquantes par la moyenne du marqueur ;
6. PCA avec `prcomp()` ;
7. préparation des objets GAPIT `Y`, `GD`, `GM` ;
8. GWAS avec plusieurs modèles : **GLM, MLM, CMLM, FarmCPU, BLINK** ;
9. génération de tableaux de SNP significatifs et suggestifs.

## Installation R

Dans R ou RStudio :

```r
install.packages(c("data.table", "ggplot2", "qqman", "devtools"))
devtools::install_github("jiabowang/GAPIT")
```

## Lancer tout le pipeline

Place-toi dans le dossier racine du projet, puis lance :

```r
source("scripts/03_run_all.R")
```

Ou étape par étape :

```r
source("scripts/01_prepare_data_R_only.R")
source("scripts/02_run_GWAS_GAPIT_R_only.R")
```

## Modifier les paramètres QC

Les paramètres sont dans :

```r
scripts/00_config.R
```

Valeurs par défaut :

```r
MAX_MISSING_INDIVIDUAL <- 0.10
MAX_MISSING_MARKER     <- 0.10
MIN_MAF                <- 0.05
N_PCS                  <- 3
GAPIT_MODELS <- c("GLM", "MLM", "CMLM", "FarmCPU", "BLINK")
```

Pour un petit panel, tu peux diminuer `MIN_MAF` à `0.03` ou `0.01`, mais il faut le justifier.

## Format du fichier phénotype

Le fichier phénotype doit ressembler à ceci :

```text
Taxa    Trait
Line_001    45.2
Line_002    38.7
Line_003    51.4
```

La colonne `Taxa` doit correspondre aux noms des lignées dans le PED, c'est-à-dire la colonne IID.

## Pourquoi imputer les données manquantes ?

GAPIT peut produire l'erreur suivante :

```text
<<GAPIT says: Missing data is not allowed for numerical genotype data>>
```

Le script `01_prepare_data_R_only.R` évite cette erreur en imputant les génotypes manquants par la moyenne de chaque SNP après le filtrage QC.

## Sorties principales

Dans `figures/` :

- `hist_individual_missingness.pdf`
- `hist_marker_missingness.pdf`
- `hist_maf_before_qc.pdf`
- `PCA_PC1_PC2.pdf`

Dans `results/` :

- `individual_missingness.tsv`
- `marker_missingness.tsv`
- `marker_info_before_qc.tsv`
- `marker_info_after_qc.tsv`
- `genotype_numeric_qc_with_NA.rds`
- `genotype_numeric_qc_imputed.rds`
- `PCA_scores.tsv`
- `GAPIT_pheno_Y.tsv`
- `GAPIT_genotype_GD.tsv`
- `GAPIT_map_GM.tsv`
- `gapit_inputs.rds`
- `significance_thresholds.tsv`
- dossiers `GAPIT_GLM/`, `GAPIT_MLM/`, `GAPIT_CMLM/`, `GAPIT_FarmCPU/`, `GAPIT_BLINK/`

## Interprétation rapide des modèles

- **GLM** : modèle simple, utile comme contrôle initial, mais sensible à la structure de population.
- **MLM** : corrige mieux la parenté et la structure via matrice de kinship.
- **CMLM** : variante compressée du MLM, souvent plus rapide.
- **FarmCPU** : modèle multi-locus souvent performant en génétique végétale.
- **BLINK** : extension rapide et puissante, souvent utilisée pour les grands jeux de SNP.

## Seuils de significativité

Le script calcule :

```r
Bonferroni = 0.05 / nombre_de_SNP
Suggestif  = 1 / nombre_de_SNP
```

Ces seuils sont sauvegardés dans :

```text
results/significance_thresholds.tsv
```

## Limites importantes

Ce pipeline est directement exploitable pour apprendre et documenter une analyse sur GitHub. Pour une publication scientifique, il faudra :

- utiliser de vraies mesures phénotypiques ;
- vérifier la qualité biologique du panel ;
- ajuster le nombre de PCs ;
- discuter la structure de population ;
- annoter les SNP significatifs avec le génome de référence du blé ou du modèl d'étude ;
- éviter de supprimer automatiquement les SNP sur Hardy-Weinberg sans justification, surtout pour des lignées comme le blé.

## Auteur
Mariano KPATENON
Dr. Génétique et Génomique
Université de Montpellier
Projet préparé pour une analyse GWAS blé à partir de fichiers PED/MAP, en workflow 100% R.