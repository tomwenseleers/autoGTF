# A paired, cell-type-resolved analysis of the interferon response in Kang et al. (2018).
# From the repository root, Rscript --vanilla benchmarks/interferon.R [cache-directory]
suppressPackageStartupMessages(library(autoGTF))
suppressPackageStartupMessages(library(SingleCellExperiment))
args <- commandArgs(TRUE)
cache <- if (length(args)) args[1] else file.path(tempdir(),"autoGTF")
out <- file.path("benchmarks","results")
fig <- file.path("autoGTF-paper","source","figures")
for (d in c(cache,out,fig)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
file <- file.path(cache,"Kang18.rda")
url <- "https://experimenthub.bioconductor.org/fetch/2259"
if (!file.exists(file)) {
    options(timeout=max(getOption("timeout"),600))
    temp <- tempfile(tmpdir=cache)
    download.file(url,temp,mode="wb")
    stopifnot(file.rename(temp,file))
}
if (tools::md5sum(file) != "b890d4b6a805f6f7be00e89927d4b34e")
    stop("Data version differs from the paper. Verify the source and version.")
load(file)
write_table <- function(x,stem) write.csv(x,file.path(out,paste0("interferon_",stem,".csv")),row.names=FALSE)

# Eight paired samples, two conditions. Keep types with at least 15
# singlets per donor-condition pair. No expression value enters this rule.
meta <- as.data.frame(colData(sce))
idx <- with(meta,which(multiplets=="singlet" & !is.na(ind) & !is.na(stim) & !is.na(cell)))
tab <- with(meta[idx,],table(ind,stim,cell))
audit <- data.frame(type=dimnames(tab)[[3]],cells=apply(tab,3,sum),minimum=apply(tab,3,min))
audit$eligible <- audit$minimum >= 15
write_table(audit,"cells")
types <- c("CD14+ Monocytes","FCGR3A+ Monocytes","B cells","CD4 T cells","CD8 T cells","NK cells")
stopifnot(length(types)==6, setequal(types,audit$type[audit$eligible]))
idx <- idx[meta$cell[idx] %in% types]
C <- counts(sce)[,idx]
dat <- meta[idx,]
donor <- sort(unique(as.character(dat$ind)))
D <- length(donor)
T0 <- length(types)
stopifnot(D==8L,ncol(C)==23981L,!anyDuplicated(rownames(C)))
stratum <- with(dat,match(ind,donor)+D*(match(cell,types)-1L)+D*T0*(match(stim,c("ctrl","stim"))-1L))
groups <- split(seq_along(idx),stratum)
stopifnot(length(groups)==D*T0*2,all(lengths(groups)>=15))
labels <- c("CD14 mono","FCGR3A mono","B","CD4 T","CD8 T","NK")

# Split cells within each donor, type and condition. The last cell of
# each odd-sized group is left out. The halves share biological donors.
profiles <- function(seed) {
    set.seed(seed)
    block <- integer(ncol(C))
    for (g in groups) {
        h <- length(g) %/% 2L
        block[sample(g,2L*h)] <- rep(1:2,each=h)
    }
    one <- function(h) {
        i <- which(block==h)
        A <- Matrix::sparseMatrix(i=i,j=stratum[i],x=1,dims=c(ncol(C),2L*D*T0))
        M <- as.matrix(C %*% A)
        lib <- colSums(M)
        stopifnot(all(lib>0))
        # Libraries use all genes before any feature screening.
        logc <- log2(10 + sweep(M,2,lib/1e6,"/"))
        J <- seq_len(D*T0)
        E <- logc[,J+D*T0]-logc[,J]
        dim(E) <- c(nrow(C),D,T0)
        bulk <- M[,J]+M[,J+D*T0]
        dim(bulk) <- dim(E)
        list(E=E,bulk=bulk,lib=range(lib),cells=length(i))
    }
    list(train=one(1L),test=one(2L))
}

analyse <- function(z, held=NULL, seed=1L, ng=1000L, cap=24L, detail=FALSE) {
    tr <- if (is.null(held)) seq_len(D) else setdiff(seq_len(D),held)
    te <- if (is.null(held)) tr else held
    abundance <- rowSums(z$train$bulk[,tr,,drop=FALSE],dims=1)
    keep <- order(-abundance,rownames(C),method="radix")[seq_len(ng)]
    train <- z$train$E[keep,tr,,drop=FALSE]
    test <- z$test$E[keep,te,,drop=FALSE]
    fit <- function(ic,model="cp",phi=NULL) {
        set.seed(seed)
        gtf(train,model=model,ic=ic,dispersion=phi,intercept=FALSE,ncores=1,
            max_rank=if (model=="cp") cap else dim(train))
    }
    a <- fit("prediction")
    b <- fit("support")
    tuck <- fit("prediction","tucker")
    mean_type <- function(x) {
        out <- apply(x,c(1,3),mean)
        array(out,c(dim(x)[1],1,T0))
    }
    broadcast <- function(x,n) x[,rep(1L,n),,drop=FALSE]
    predict_test <- function(x) if (is.null(held)) x else mean_type(x)
    # A second target is the mean response in a new donor. For this
    # exploratory sensitivity analysis, treat donor-to-donor variation as
    # noise. Estimate one variance from training deviations within type.
    type_mean <- mean_type(train)
    df <- ng*T0*(length(tr)-1L)
    phi <- sum((train-broadcast(type_mean,length(tr)))^2)/df
    shared <- fit("prediction",phi=phi)
    projected <- broadcast(mean_type(predict(shared)),length(te))
    f <- list(Zero=0, Pooled=array(rowMeans(train,dims=1),dim(test)),
              ByType=broadcast(type_mean,length(te)),Shared=projected,
              Prediction=predict_test(predict(a)), Support=predict_test(predict(b)),
              Tucker=predict_test(predict(tuck)))
    if (is.null(held)) f$Raw <- train
    mse <- vapply(f,function(x) mean((test-x)^2),numeric(1))
    row <- data.frame(seed=seed,held=if(is.null(held)) 0 else held,genes=ng,cap=cap,
         k_prediction=a$k,k_support=b$k,k_shared=shared$k,donor_variance=phi,tucker=paste(tuck$ranks,collapse="/"),
         screened=paste(tuck$unfolding_ranks,collapse="/"),
         dispersion=a$dispersion,t(mse),check.names=FALSE)
    if (!detail) return(row)
    ht <- mean_type(f$Prediction)[,1,]
    htest <- mean_type(test)[,1,]
    gene <- rownames(C)[keep]
    stats <- data.frame(gene=gene,fit=rowMeans(ht),test=rowMeans(htest),
                     fit_range=apply(ht,1,function(x) diff(range(x))),
                     test_range=apply(htest,1,function(x) diff(range(x))))
    stats$positive_pairs <- rowSums(test>0,dims=1)
    colnames(ht) <- colnames(htest) <- labels
    # Rank by the fitted donor-average response, independently of the test values.
    pick <- head(order(-stats$fit),12)
    high <- data.frame(stats[pick,],ht[pick,],htest[pick,],check.names=FALSE)
    names(high)[7:18] <- paste(rep(c("fit","test"),each=6),rep(labels,2),sep="_")
    write_table(high,"leading")
    write_table(stats[order(-stats$fit),],"genes")
    write_table(data.frame(type=labels,
        held_rmse=sqrt(apply((test-f$Prediction)^2,3,mean)),
        zero_rmse=sqrt(apply(test^2,3,mean)),
        mean_rmse=sqrt(apply((test-f$ByType)^2,3,mean)),
        concordance=vapply(seq_len(T0),function(j) cor(ht[,j],htest[,j]),numeric(1))),
        "types")
    print(high[,1:6],digits=4)
    print(c(cells_per_half=z$train$cells,training_library=z$train$lib,test_library=z$test$lib))
    row
}
base <- profiles(1801)
main <- analyse(base,seed=1801,detail=TRUE)
print(main)
write_table(main,"main")
folds <- do.call(rbind,lapply(seq_len(D),function(h) analyse(base,held=h,seed=1801+h)))
write_table(folds,"donors")
tech <- rbind(main,do.call(rbind,lapply(1802:1812,function(b) analyse(profiles(b),seed=b))))
write_table(tech,"splits")
sens <- rbind(main,analyse(base,seed=1801,ng=500L),analyse(base,seed=1801,ng=2000L),
              analyse(base,seed=1801,cap=12L),analyse(base,seed=1801,cap=36L))
write_table(sens,"sensitivity")
print(folds)
print(tech)
print(sens)
for (d in list(folds,tech)) print(sqrt(colMeans(d[c("Zero","Pooled","ByType","Shared","Prediction","Support","Tucker")])))
stopifnot(all(is.finite(tech$Prediction)),all(is.finite(folds$Prediction)),nrow(folds)==8)
if (file.exists("benchmarks/plot_interferon.R")) source("benchmarks/plot_interferon.R")
