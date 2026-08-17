############ Gene Expression Analysis ##########
setwd()
getwd()
## installation and loading of packages
#1) gdata : to read the file and manipulate
#install.packages("gdata")
library(gdata)

#2) gplots : to generate the plots
#install.packages("gplots")
library(gplots)

#3) affy : contains functions for array analysis
#if (!require("BiocManager", quietly = TRUE))
# install.packages("BiocManager")

#BiocManager::install("affy")
library(affy)

#4) limma : for analysis of DGE
# BiocManager::install("limma")
library(limma)

#5) BH :
#install.packages("BH")
library(BH)

#6) plogr :
#install.packages("plogr")
library(plogr)

#7) makecdfenv
#BiocManager::install("makecdfenv")
library(makecdfenv)

#8) affxparser
#BiocManager::install("affxparser")
library(affxparser)

mydata=ReadAffy()
mydata
View(mydata)

image(mydata[,1])
image(mydata[,2])
image(mydata[,3])
image(mydata[,4])
image(mydata[,5])
image(mydata[,6])

#### Boxplot #####################
?boxplot
boxplot(mydata,las=2,col=c("red","red","blue","blue","blue","blue"),
                           names=c("C1","C2","T1","T2","T3","T4"))


######### Normalization using RMA ##############

norm_data = rma(mydata)

#1) background correction
#2) Normalization
#3) summarization

norm_data_count=exprs(norm_data)
View(norm_data_count)

boxplot(exprs(norm_data),las=2,col=c("red","red","blue","blue","blue","blue"),
        names=c("C1","C2","T1","T2","T3","T4"))

#### Calculate significance between two groups by p value using t-test

p_val=apply(norm_data_count,1,function(x){t.test(x[1:2],x[3:6])$p.value})
View(p_val)

combine_pval=cbind(norm_data_count,p_val)
View(combine_pval)
 
##### Calculate fold change
# T vs C
#1) Combine all control by taking mean of it's expression

mean_cntrl = rowMeans(combine_pval[,c("control1.CEL","control2.CEL")],na.rm = TRUE)
View(mean_cntrl)

all_table=cbind(combine_pval,mean_cntrl)
View(all_table)

#2) Calculating Fold Change for T vs C
fold_change = all_table[,3:6]- all_table[,8]
View(fold_change)

colnames(fold_change)=c("T1vsC","T2vsC","T3vsC","T4vsC")

final_result=cbind(all_table,fold_change)
View(final_result)

### Export the result
?write.table
write.table(final_result,"Microarray_result_TvsC.xls",quote=FALSE,
            sep="\t",col.names=NA)


       