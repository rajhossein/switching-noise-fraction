#!/bin/bash
# Tabula Sapiens release 1.0 (figshare 14267219): the 22 organs used (~17 GB zipped)
set -e
mkdir -p h5ad && cd h5ad
[ -f TS_Bladder.h5ad ] || { wget -q --show-progress -O TS_Bladder.h5ad.zip https://ndownloader.figshare.com/files/34701958 && unzip -o TS_Bladder.h5ad.zip && rm TS_Bladder.h5ad.zip; }
[ -f TS_Blood.h5ad ] || { wget -q --show-progress -O TS_Blood.h5ad.zip https://ndownloader.figshare.com/files/34701964 && unzip -o TS_Blood.h5ad.zip && rm TS_Blood.h5ad.zip; }
[ -f TS_Eye.h5ad ] || { wget -q --show-progress -O TS_Eye.h5ad.zip https://ndownloader.figshare.com/files/34701970 && unzip -o TS_Eye.h5ad.zip && rm TS_Eye.h5ad.zip; }
[ -f TS_Fat.h5ad ] || { wget -q --show-progress -O TS_Fat.h5ad.zip https://ndownloader.figshare.com/files/34701973 && unzip -o TS_Fat.h5ad.zip && rm TS_Fat.h5ad.zip; }
[ -f TS_Heart.h5ad ] || { wget -q --show-progress -O TS_Heart.h5ad.zip https://ndownloader.figshare.com/files/34701976 && unzip -o TS_Heart.h5ad.zip && rm TS_Heart.h5ad.zip; }
[ -f TS_Kidney.h5ad ] || { wget -q --show-progress -O TS_Kidney.h5ad.zip https://ndownloader.figshare.com/files/34701979 && unzip -o TS_Kidney.h5ad.zip && rm TS_Kidney.h5ad.zip; }
[ -f TS_Large_Intestine.h5ad ] || { wget -q --show-progress -O TS_Large_Intestine.h5ad.zip https://ndownloader.figshare.com/files/34701982 && unzip -o TS_Large_Intestine.h5ad.zip && rm TS_Large_Intestine.h5ad.zip; }
[ -f TS_Liver.h5ad ] || { wget -q --show-progress -O TS_Liver.h5ad.zip https://ndownloader.figshare.com/files/34701985 && unzip -o TS_Liver.h5ad.zip && rm TS_Liver.h5ad.zip; }
[ -f TS_Lung.h5ad ] || { wget -q --show-progress -O TS_Lung.h5ad.zip https://ndownloader.figshare.com/files/34701991 && unzip -o TS_Lung.h5ad.zip && rm TS_Lung.h5ad.zip; }
[ -f TS_Lymph_Node.h5ad ] || { wget -q --show-progress -O TS_Lymph_Node.h5ad.zip https://ndownloader.figshare.com/files/34701994 && unzip -o TS_Lymph_Node.h5ad.zip && rm TS_Lymph_Node.h5ad.zip; }
[ -f TS_Mammary.h5ad ] || { wget -q --show-progress -O TS_Mammary.h5ad.zip https://ndownloader.figshare.com/files/34701997 && unzip -o TS_Mammary.h5ad.zip && rm TS_Mammary.h5ad.zip; }
[ -f TS_Muscle.h5ad ] || { wget -q --show-progress -O TS_Muscle.h5ad.zip https://ndownloader.figshare.com/files/34702000 && unzip -o TS_Muscle.h5ad.zip && rm TS_Muscle.h5ad.zip; }
[ -f TS_Pancreas.h5ad ] || { wget -q --show-progress -O TS_Pancreas.h5ad.zip https://ndownloader.figshare.com/files/34702003 && unzip -o TS_Pancreas.h5ad.zip && rm TS_Pancreas.h5ad.zip; }
[ -f TS_Prostate.h5ad ] || { wget -q --show-progress -O TS_Prostate.h5ad.zip https://ndownloader.figshare.com/files/34702006 && unzip -o TS_Prostate.h5ad.zip && rm TS_Prostate.h5ad.zip; }
[ -f TS_Salivary_Gland.h5ad ] || { wget -q --show-progress -O TS_Salivary_Gland.h5ad.zip https://ndownloader.figshare.com/files/40066918 && unzip -o TS_Salivary_Gland.h5ad.zip && rm TS_Salivary_Gland.h5ad.zip; }
[ -f TS_Small_Intestine.h5ad ] || { wget -q --show-progress -O TS_Small_Intestine.h5ad.zip https://ndownloader.figshare.com/files/34702015 && unzip -o TS_Small_Intestine.h5ad.zip && rm TS_Small_Intestine.h5ad.zip; }
[ -f TS_Spleen.h5ad ] || { wget -q --show-progress -O TS_Spleen.h5ad.zip https://ndownloader.figshare.com/files/34702018 && unzip -o TS_Spleen.h5ad.zip && rm TS_Spleen.h5ad.zip; }
[ -f TS_Thymus.h5ad ] || { wget -q --show-progress -O TS_Thymus.h5ad.zip https://ndownloader.figshare.com/files/34702027 && unzip -o TS_Thymus.h5ad.zip && rm TS_Thymus.h5ad.zip; }
[ -f TS_Tongue.h5ad ] || { wget -q --show-progress -O TS_Tongue.h5ad.zip https://ndownloader.figshare.com/files/34702030 && unzip -o TS_Tongue.h5ad.zip && rm TS_Tongue.h5ad.zip; }
[ -f TS_Trachea.h5ad ] || { wget -q --show-progress -O TS_Trachea.h5ad.zip https://ndownloader.figshare.com/files/34702033 && unzip -o TS_Trachea.h5ad.zip && rm TS_Trachea.h5ad.zip; }
[ -f TS_Uterus.h5ad ] || { wget -q --show-progress -O TS_Uterus.h5ad.zip https://ndownloader.figshare.com/files/34702036 && unzip -o TS_Uterus.h5ad.zip && rm TS_Uterus.h5ad.zip; }
[ -f TS_Vasculature.h5ad ] || { wget -q --show-progress -O TS_Vasculature.h5ad.zip https://ndownloader.figshare.com/files/34702039 && unzip -o TS_Vasculature.h5ad.zip && rm TS_Vasculature.h5ad.zip; }
ls -lh
