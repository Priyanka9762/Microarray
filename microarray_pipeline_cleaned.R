## Microarray analysis pipeline in bioconductor/R

##  Uses "Boligo" library for RMA normalization and "limma" packgae for differential gene expression estimate

## Works for Affymetrix HGU arrays



## set chip name and experiment name
# Affymetrix chip used
# Affy_chip = "hgu95av2"
  Affy_chip = "hgu133a"
# Affy_chip = "hgu133plus2"
#Affy_chip = "hgu95a"
# Affy_chip = "hugene11st"
# Affy_chip = "hgu219"

# GEO number for experiment
  gse_current = "GSE55235"

# input file  directory.
 infile_dir = "data_files"

# output file  directory.
 outfile_dir = "output_files"

# output file name for writing final gene expression table in csv format
outfile_name = paste("outfile_dir/", gse_current,"_limma_output.csv", sep="") 

##### Read the names and categories of input files 
covdesc = read.csv("covdesc.csv",header=T)


## Decide which files are control and which are treatment among the order listed in "sample" column of covdesct.csv
## Decide one of them as control and other as treatment
## Remember:   Fold change = treatment_mean/control_mean
 scontrol = "normal"  # change his according to experiment
 streatment = "RA" # change his according to experiment
 
 test_between = c(scontrol, streatment) ## As in covdesc file
 control_cols = which(covdesc$treatment == test_between[1])
 treatment_cols = which(covdesc$treatment == test_between[2])

-
#	LOAD PACKAGES

library(oligo) # normalization
library(limma) # DE analysis
library(multtest) # estimating False Diccovery Rate (FDR)
library(Cairo) ## for writing plots into image files

# load chip library for annotation. Include more if needed for a new type of chip.

if(Affy_chip == "hgu95a")
{
  library(hgu95a.db)
  library(pd.hg.u95a)
  print("Included the library files hgu95a.db and pd.hg.u95a for the selected chip HG-U95A")
}

if(Affy_chip == "hgu95av2")
{
  library(hgu95av2.db)
  library(pd.hg.u95av2)
  print("Included the library files hgu95av2.db and pd.hg.u95av2 for the selected chip HG-U95Av2")
}

if(Affy_chip == "hgu133plus2")
{
  library(hgu133plus2.db)
  library(pd.hg.u133.plus.2)
  print("Included the library files hgu133plus2.db and pd.hg.u133.plus.2 for the selected chip HG-U133plus2")
}

if(Affy_chip == "hgu133a")
{
  library(hgu133a.db)
  library(pd.hg.u133a)
  print("Included the library files hgu133a.db and pd.hg.u133a for the selected chip HG-U133A")
}

if(Affy_chip == "hgu133b")
{
  library(hgu133b.db)
  library(pd.hg.u133b)
  print("Included the library files hgu133b.db and pd.hg.u133b for the selected chip HG-U133B")
}

if(Affy_chip == "hgu133a2")
{
  library(hgu133a2.db)
  library(pd.hg.u133a.2)
  print("Included the library files hgu133a2.db and pd.hg.u133a.2 for the selected chip HG-U133A2")
}




##Read the data files (.cel files) into objects --------------------------------

## Read the names of celfiles to be loaded. 
celFiles = list.celfiles(infile_dir,full.names=T)

## read the contents of all input cel files in the above list.
rawData = read.celfiles(celFiles)

# get the sample names in rawData
sample_names = sampleNames(rawData)
print(sample_names)
cat("\n") # print a blank line

# rawData is now a ExpressionFeatureSet object. 
# this object does not contain information on phenotypes, which has to be loaded separately
# from the covdesc file.
# pData(rawData) retrieves phenodata from the ExpressionfeatureSet object as a dataframe.

pData(rawData)$gsm = rownames(pData(rawData))
pData(rawData)$source = covdesc$treatment

## print the values of rawData, ie., raw values of probes across samples.
## we print 4 probe readings across 3 samples
print(exprs(rawData)[1:4,1:3])


# Check the image files of samples one by one using oligo::image() function
# Due to some reason, not plotting many plots in one page when par(mfrow=c(2,2)) command is used.
nplots = length(sample_names)

for(i in 1:nplots){
  X11()
 image(rawData, which = i)
 }


## Scatter plot between pairs of arrays
par(font.lab=2, font.axis=2)
plot(exprs(rawData)[,1], exprs(rawData)[,2], 
          main="typical scatter plot between 2 arrays", pch=20, cex=0.5,
          xlab = "Normal sample 1", ylab="Normal sample 2" )

## Create MA plots for pair(s) of data (eg., between sample 1 and 2
#MAplot(exprs(rawData)[, 1:3], pairs=TRUE, transfo=log2, plotFun=plot)

## density plot of data sets before normalizationtransfo-
#oligo::hist(rawData, transfo=log2, which=c("pm", "mm", "bg", "both", "all"), nsample=10000)
## Note:  transfo=log2 is necessary to convert to log2 scale.
X11()
par(font.lab=2, font.axis=2)
oligo::hist(rawData, transfo=log2, which=c("pm"), 
	        main="density plots of pm probes before normalization", font.lab=2,
                )


## Boxplot before normalization
xlabs = as.character(covdesc$treatment)
X11()
par(font.lab=2, font.axis=2)  ## for boxplot, this is how we have to get font thickness
oligo::boxplot(rawData, target="core",  which="pm", boxwex=0.5, las=3, names = xlabs, 
	           main="Boxplot of pm probes before normalization",
		   ylab = "log2(Expression) of individual probes "
              )

# normalize with RMA algorithm.
normalizedData = rma(rawData)


# generate expression values matrix
expval = exprs(normalizedData)
prbnames = rownames(expval)
clnames = colnames(expval)


## get rid of ".cel" extension names from clnames and from colnames(expval)
nme = strsplit(colnames(expval), "\\.")
for(i in 1:ncol(expval)){
    clnames[i] = strsplit(colnames(expval), "\\.")[[i]][1]
}
colnames(expval) = clnames


## density plot of data sets after normalization. 
#oligo::hist(rawData, transfo=log2, which=c("pm", "mm", "bg", "both", "all"), nsample=10000)
## since the output of RMA is already log transformed, tranfo=log2 parameter is not included.
## transfo = identity is used. Even this is not needed. can be removed.
X11()
oligo::hist(normalizedData, transfo=identity, main="density plots of gene expressions after normalization", font.lab=2)

## Boxplot After normalization
xlabs = as.character(covdesc$treatment)
X11()
par(font.lab=2, font.axis=2)  ## for boxplot, this is how we have to get font thickness
oligo::boxplot(normalizedData, target="core", boxwex=0.5, las=3, names = xlabs, main="boxplot of expression of probesets (genes) after RMA normalization", ylab = "log2(Expression)")


## MA plot between pairs of samples using oligo library function
#X11()
#MAplot(normalizedData[,8:10], pairs=TRUE, plotFun=plot, main="Example MA plots between 3 samples after RMA normalization")

## MA-plot between average log expression and difference in log expression of control and treatment sets.
rm_control = rowMeans(expval[,control_cols])
rm_treatment = rowMeans(expval[,treatment_cols])
#expmat = as.matrix(data.frame(rm_control, rm_treatment))
#expset = ExpressionSet(expmat)
X11()
plot( (rm_control + rm_treatment)/2, (rm_control-rm_treatment), pch=20, cex=0.3, xlab="Average log expressions",        ylab="Difference in log expressions", main="MA plot between mean expression of control and treatment", font.lab=2   )
segments(0,0,20,0, lwd = 2, col="red")


## Differential Expression analysis by limma package and algorithm--------------------------

# create design matrix for the test: group samples into 2 groups
groups = pData(rawData)$source 
f = factor(groups,levels=test_between)
design = model.matrix(~ 0 + f)
colnames(design) = test_between

# use makeContrasts() to create a contrast matrix that shows which is control and which is treatment.
fstring = paste(test_between[2],"-",test_between[1], sep="")
contrast.matrix = makeContrasts(fstring,levels=design)

# lmFit() calculates mean expression levels in each group
# data.fit is an MArrayLM onject defined in limma
# first two columns contain mean log expression values of the two conditions
data.fit = lmFit(expval,design)

# contrasts.fit() fits the contrast.matrix to the data.fit object with the log mean expression values
data.fit.con = contrasts.fit(data.fit,contrast.matrix)

# perform moderated t-test using limma (eBayes())
data.fit.eb = eBayes(data.fit.con)

# Volcano plots with the uncorrected and corrected p-values
X11()
## log2 fold change versus uncorrected p-value
volcanoplot(data.fit.eb,coef=1,col="cornflowerblue", xlab = "log2(Fold Change)", 
	    ylab = "-log10(p-value)",
	    main="Volcano plots between Fold Change and uncorrected p-values", font.lab = 2)

# multiple hypothesis correction
# In the resulting table, probes are sorted by p-value (lowest to highest)
## We can use this table to pick genes with top n values of p in ascending order.
tab = topTable(data.fit.eb,coef=1, number = nrow(normalizedData),adjust.method="BH",sort.by = "P") 

## However, we need to combine this data with other tables like annotation etc.
## Therefore, we will restore the order to same order of probes in our data so that we can combine
#   with other data.
# The below data frame "limma_output" has data of table "tab" with same probe id order as normalizedData.
###limma_output = tab[order(match(rownames(tab), rownames(fData(normalizedData)))), , drop = FALSE]
limma_output = tab[order( match(rownames(tab), rownames(normalizedData)) ), , drop = FALSE]

## the drop = FALSE argument ensures that the resulting subset maintains its original data frame structure, even if only a single column or row is selected.

# Volcano plots with the corrected p-values
X11()
# Volcano plots with the FDR adjusted p-values
plot(limma_output$logFC, -log10(limma_output$adj.P.Val), pch=20, cex=0.4, col="blue",
       xlab = "log2(Fold Change)", ylab = "-log10(p-value)", font.lab=2,
      main="Volcano plot between Fold Change and FDR adjusted p-vlaues")



#	ANNOTATE
#  We create the following command as a string by replacing the selected chipname
#  indicated by Affy_chip variable value at appropriate places.
#  Then we evaluate the string as a command in R.

#annot = data.frame(ENTREZID=sapply(as.list(hgu133aENTREZID), paste, collapse=", "),ACCNUM=sapply(as.list(hgu133aACCNUM), paste, collapse=", "), SYMBOL=sapply(as.list(hgu133aSYMBOL), paste, collapse=","), DESC=sapply(as.list(hgu133aGENENAME), paste, collapse=", "), ACHROMOSOME=sapply(as.list(hgu133aCHR), paste, collapse=", "))

## Same above command is created and executed below by automatically including the chip name.

entrez_id = parse(text = paste(Affy_chip, "ENTREZID", sep="") )
accession_number = parse(text = paste(Affy_chip, "ACCNUM", sep="") )
gene_symbol = parse(text = paste(Affy_chip, "SYMBOL", sep="") )
gene_name = parse( text = paste(Affy_chip, "GENENAME", sep="") )
chromosome = parse( text = paste(Affy_chip, "CHR", sep="") )

begin_string = "data.frame("
end_string = ")"

str1 = paste("ENTREZID=sapply(as.list(",entrez_id, "),  paste, collapse=\', \'),", sep="")
str2 = paste("ACCNUM=sapply(as.list(",accession_number, "),  paste, collapse=\', \'),", sep="")
str3 = paste("SYMBOL=sapply(as.list(",gene_symbol, "),  paste, collapse=\', \'),", sep="")
str4 = paste("GENENAME=sapply(as.list(",gene_name, "),  paste, collapse=\', \'),", sep="")
str5 = paste("CHROMOSOME=sapply(as.list(",chromosome, "),  paste, collapse=\', \')", sep="")

annot_command = paste(begin_string, str1, str2, str3, str4, str5, end_string, sep="")

annot = eval(parse(text=annot_command))

df = data.frame(prbnames, annot, limma_output, expval)


## Write output files and plots


outfile_name = paste("output_files/", gse_current,"_limma_output.csv", sep="") 

#write this table to file
write.csv(df, file=outfile_name, row.names=FALSE)



## Save the important plots as image files into output directory




outfile = paste(outfile_dir, "/", "2_density_plots_after_RMA_normalization.png", sep="")
Cairo(file=outfile,
      type="png",
      units="px", 
      width=600, 
      height=700, 
      pointsize=12, 
      dpi="auto")
oligo::hist(normalizedData, transfo=identity, nsample=10000, main="density plots of gene expressions after normalization", font.lab=2)
dev.off()




outfile = paste(outfile_dir, "/", "3_boxplot_of_probes_before_RMA_normalization.png", sep="")
Cairo(file=outfile,
      type="png",
      units="px", 
      width=600, 
      height=700, 
      pointsize=12, 
      dpi="auto")
par(font.lab=2, font.axis=2)  ## for boxplot, this is how we have to get font thickness
boxplot(rawData, target="core", boxwex=0.5, las=3, names = xlabs, main="Boxplot of pm probes before normalization", ylab = "log2(Expression) of individual probes ")
dev.off()



outfile = paste(outfile_dir, "/", "4_boxplot_of_expression_of_genes_after_RMA_normalization.png", sep="")
Cairo(file=outfile,
      type="png",
      units="px", 
      width=600, 
      height=700, 
      pointsize=12, 
      dpi="auto")
par(font.lab=2, font.axis=2)  ## for boxplot, this is how we have to get font thickness
boxplot(normalizedData, target="core", boxwex=0.5, las=3, names = xlabs, main="boxplot of expression of genes after RMA normalization", ylab = "log2(Expression)")
dev.off()


outfile = paste(outfile_dir, "/", "5_MA-plot_between_mean_of_control_and_traeatment_samples.png", sep="")
Cairo(file=outfile,
      type="png",
      units="px", 
      width=600, 
      height=700, 
      pointsize=12, 
      dpi="auto")
plot( (rm_control + rm_treatment)/2, (rm_control-rm_treatment), pch=20, cex=0.3, xlab="Average log expressions",ylab="Difference in log expressions", 
        main="MA plot between mean expression of control and treatment", font.lab=2   )
segments(0,0,20,0, lwd = 2, col="red")
dev.off()


outfile = paste(outfile_dir, "/", "6_Volcano_plots_between_uncorrected_p-values_and_fold_changes.png", sep="")
Cairo(file=outfile,
      type="png",
      units="px", 
      width=600, 
      height=700, 
      pointsize=12, 
      dpi="auto")
volcanoplot(data.fit.eb,coef=1,col="cornflowerblue", xlab = "log2(Fold Change)", ylab = "-log10(p-value)",
	    main="Volcano plots between Fold Change and uncorrected p-values", font.lab = 2)
dev.off()


outfile = paste(outfile_dir, "/", "7_Volcano_plots_between_corrected_p-values_and_fold_changes.png", sep="")
Cairo(file=outfile,
      type="png",
      units="px", 
      width=600, 
      height=700, 
      pointsize=12, 
      dpi="auto")
plot(limma_output$logFC, -log10(limma_output$adj.P.Val), pch=20, cex=0.4, col="blue",
       xlab = "log2(Fold Change)", ylab = "-log10(p-value)", font.lab=2,
      main="Volcano plot between Fold Change and FDR adjusted p-vlaues")

dev.off()











###Investigation Section  Not a part of the analysis pipeline 

### Just to test any quiestions arising out of curiosity

### Question-1 :  The Fold cganges between treatment and control means of a gene are computed in limma lodel
#### Using the fitted coefficeints. In what way this is different from direct naive computation of expression data?


# Arithmetic Mean and Fold Change
# compute Fold change = treatment/control

control_samples = length(control_cols)
treatment_samples = length(treatment_cols)

# creating empty vectors of length equals number of rows in expval.
control_data =  rep(0, nrow(expval))
treatment_data   =  rep(0,nrow(expval))

# Summing all columns of lean. Since expression values from RMA are in log2 scale,
#    convert them to linear scale.
for(i in control_cols)
{
 control_data = control_data + 2^expval[,i]
}

# summing all columns of obese
for(i in treatment_cols)
{
 treatment_data = treatment_data + 2^expval[,i]
}
control_linear_mean = (control_data/control_samples)
treatment_linear_mean = (treatment_data/treatment_samples)

# Fold change is oa column divided by ra column. We get fold change for all genes.
FC_linear = as.vector(treatment_linear_mean/control_linear_mean)


FC_log2 = log2(FC_linear)

FC_linear = round(FC_linear, 4)
FC_log2 = round(FC_log2,4)

## Histogram of FC_log2
X11()
hist(FC_log2, breaks=60, xlim=c(-2,2), xlab = "log2(Fold Change with arithmetic means)", font.lab=2) 

## Correlation between limma fold changes and direct arithmetic mean fold changes
X11()
plot(limma_output$logFC, FC_log2, cex=0.3, pch=20, xlab="log2(Fold Change) from limma model fit", 
            ylab = "log2(Fold Change) directly computed from expressions", 
	    main="Comparing Fold changes from limma model and arithmetic means", font.lab=2)


## Question-2 : Suppose we take the expression levels and compute geometric mean directly (outside limma model) and
##                    compute Fold changes with the geometric mean. How well it correlates with 
##                    fold changes coputed using Arithmetic mean?


# Geometric Mean and Fold Change

# compute Fold change = obese/lean

# creating empty vectors of length equals number of rows in expval.
obese_data =  rep(0, nrow(expval))
lean_data   =  rep(0,nrow(expval))

## geometric mean = exp(mean(log(x))). But here, expval is in log2 scale. So, geometric mean = 2^(mean(log(x)))

## control.g and treatment.g are mean(log(x))
control.g = apply(expval[, control_cols], 1, mean) # passing 1 means the mean will be calculated along rows)
treatment.g = apply(expval[, treatment_cols], 1, mean) # passing 1 means the mean will be calculated along rows)

## geometric mean is 2^( mean(log(x)) )
control.g.mean = 2^control.g
treatment.g.mean = 2^treatment.g

# Fold change of geometric mean is treatment column divided by control column. We get fold change for all genes.
FC.g_linear = as.vector(treatment.g.mean/control.g.mean)

FC.g_log2 = log2(FC.g_linear)

FC.g_linear = round(FC.g_linear, 4)
FC.g_log2 = round(FC.g_log2,4)

## Histogram of FC_log2
X11()
hist(FC.g_log2, breaks=60, xlim=c(-2,2), main="Histogram of log2(Fold Change with geometric mean)")

X11()
plot(FC_log2, FC.g_log2, xlim=c(-4,4), cex=0.3, pch=19,
     xlab = "log2(Fold Change in arithmetic mean)", ylab = "log2(Fold Change in geometric mean",
      main="correlation between log2(Fold Change) in arithmetic and Geometric means", font.lab=2)
segments(0, -10, 0, 10)
segments(-10,0,10, 0)
