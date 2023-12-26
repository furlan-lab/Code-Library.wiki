# prepare your data
1) Wherever your experiment is located, create a 'geo_upload' folder

2) Prepare single cell data

in R:
```
meta<-seu@meta.data
names(meta) # double check that you want to keep all the columns of your metadata, if not subset columns above

#add umap coordinates to metadata 

meta$UMAP_1<-seu@reductions$umap@cell.embeddings[,1]
meta$UMAP_2<-seu@reductions$umap@cell.embeddings[,2]

write.csv(meta, file.path( "geo_upload/metadata.csv"))
```

3) Export processed count matrices, if you have more assays (ADT,ATAC, etc) create separate files

```
sct_mat<-seu@assays$SCT@data %>% as.sparse()

write.csv(sct_mat, file.path("geo_upload/rna_counts_processed.csv"))
```

Copy cellranger bams or fastqs of sample runs to folder, make sure they have unique file names.

<img width="724" alt="image" src="https://github.com/furlan-lab/Code-Library/assets/94873838/ba207bf7-94db-479d-87f6-303b965256ed">

If you have something like this, then your folder is ready!

# upload

4) Go here: https://www.ncbi.nlm.nih.gov/geo/info/seq.html and click on 
<img width="369" alt="image" src="https://github.com/furlan-lab/Code-Library/assets/94873838/34bb0d00-ab27-4316-8f30-52be206e44bc">

It will direct you to making an NCBI account if you don't already have one

5)Fill out your profile. Here is an example. Hit 'save'. 
<img width="931" alt="image" src="https://github.com/furlan-lab/Code-Library/assets/94873838/ac6289e7-34d1-4f2e-b634-39dbe0becf93">

6) Then go back a page and hit 'transfer files' again. Something like this should pop up.
<img width="809" alt="image" src="https://github.com/furlan-lab/Code-Library/assets/94873838/5a13c6c1-6dd3-49cb-a503-f7e2dbc83ccd">


find this 
<img width="401" alt="image" src="https://github.com/furlan-lab/Code-Library/assets/94873838/82ea7585-aaab-4583-9e1d-04c9d1c0309a">

and this
<img width="470" alt="image" src="https://github.com/furlan-lab/Code-Library/assets/94873838/dedbf13c-c038-4706-94a0-31edcccb3899">


7) Edit these lines of code, then run on terminal/bash on r markdown

```
ncftp
set passive on
set so-bufsize 33554432

#make sure below line is geoftp:PASSWORD FROM ABOVE@ftp-private.ncbi.nlm.nih.gov
#so for me it looks like 

open ftp://geoftp:inAlwokhodAbnib5@ftp-private.ncbi.nlm.nih.gov

#change this to your directory found in step 6
cd uploads/owaltner@orcid_MlmJa2eM

#change this to the path to your geo_upload directory
put -R /fh/fast/furlan_s/.../geo_upload

```
8) Nagivate to geo_upload directory and get Md5 checksums

```
cd /fh/fast/furlan_s/.../geo_upload
md5sum rna_counts_processed.csv
#i got this string: f2a01b9c6ee751a97ddeda99301da43a
md5sum metadata.csv
#returned this: edfeaa082abe9797b4033be75dd905da 
```
9) Insert md5sum values in sheet 2 of GEO metadata excel spreadsheet

<img width="936" alt="image" src="https://github.com/furlan-lab/Code-Library/assets/94873838/30f656c3-1769-43ff-8f3e-df0ad5cc7025">


10) navigate to GEO submission page and select:
<img width="806" alt="image" src="https://github.com/furlan-lab/Code-Library/assets/94873838/20dbd3f0-9d6f-423f-98b6-211e154c21a8">

12)

