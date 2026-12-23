# Check the archived tables and the manuscript summaries. No data downloads.
res_dir <- "benchmarks/results"

edge <- read.csv(file.path(res_dir, "null_edge.csv"))
stopifnot(all(edge$emp_mean < edge$sf_bound))
stopifnot(all(edge$emp_q95 < edge$btis95_bound))

fp <- read.csv(file.path(res_dir, "null_fp.csv"))
stopifnot(all(fp$fp_rate[fp$criterion == "prediction"] == 0))
stopifnot(all(fp$fp_rate[fp$criterion == "support_analytic"] == 0))
stopifnot(mean(fp$fp_rate[fp$criterion == "support_mc"]) <= 0.05)

snr <- read.csv(file.path(res_dir, "gaussian_cp_snr.csv"))
stopifnot(all(snr$exact[snr$method == "prediction" & snr$d0 >= 22] == 1))
stopifnot(snr$exact[snr$method == "support_mc" & snr$d0 == 14] >= 0.90)

sp <- read.csv(file.path(res_dir, "sparse_cp.csv"))
stopifnot(sp$r2[sp$method == "sparse_cp" & sp$d0 == 17] > 0.75)
stopifnot(sp$r2[sp$method == "dense_cp" & sp$d0 == 17] < 0.15)

tk <- read.csv(file.path(res_dir, "tucker_recovery.csv"))
stopifnot(all(tk$exact[tk$criterion %in% c("prediction", "support")] == 1))

fam <- read.csv(file.path(res_dir, "edf_ntf_grid.csv"))
stopifnot(all(fam$null_exact == 1))
stopifnot(mean(fam$sig_exact) >= 0.99)

comp <- read.csv(file.path(res_dir, "completion.csv"))
stopifnot(all(comp$exact == 1))
stopifnot(all(comp$r2_eval >= 0.84))

gc <- read.csv(file.path(res_dir, "gcms_parafac.csv"))
stopifnot(gc$k_hat == gc$k_true, gc$matched == gc$k_true, gc$recon_r2 > 0.999)

eem <- read.csv(file.path(res_dir, "eem_fluorescence.csv"))
stopifnot(eem$k_hat == eem$k_true, eem$r2_all > 0.99, eem$r2_masked > 0.90)

sc <- read.csv(file.path(res_dir, "openmp_scaling.csv"))
stopifnot(max(sc$speedup) >= 3.5)
for (t in unique(sc$task)) {
  stopifnot(length(unique(sc$k_hat[sc$task == t])) == 1L)
}

# Recompute the published summaries from the independent validation tables.
load_result <- function(name) {
    d <- read.csv(file.path("benchmarks","results",paste0(name,".csv")),
                  stringsAsFactors=FALSE)
    stopifnot(nrow(d)>0L,!anyDuplicated(names(d)))
    d
}
close_value <- function(x,y,tol=1e-5) {
    stopifnot(length(x)==length(y),length(x)>0L,all(is.finite(x)),
              all(is.finite(y)),all(abs(x-y)<=tol))
}
v <- load_result("split_validation")
stopifnot(nrow(v)==10L, all(table(v$averages,v$strength)==1L),
          all(v$nrep==400L),all(v$free<=v$known),all(v$known<=v$fitted),
          all(v$false_known==0L),all(v$false_free==0L),
          all(v$absent_known>=0 & v$absent_known<=v$nrep),
          all(v$absent_free>=0 & v$absent_free<=v$absent_known))
signals <- v[v$strength==5,]
signals <- signals[order(signals$averages),]
stopifnot(nrow(signals)==2L,identical(signals$averages,c(1L,16L)))
close_value(as.vector(as.matrix(signals[,c("fitted","known","free")])),c(39,400,12,373,7,359),0)

caps <- load_result("crossed_caps")
rot <- load_result("crossed_rotations")
stopifnot(nrow(caps)==4L,all(caps$k==caps$cap),all(caps$cap==1:4),
          nrow(rot)==18L,all(rot$k==rot$m^2),all(rot$tight_k==rot$m^2),
          all(table(rot$m,rot$pair,rot$rotated)==1L))
close_value(caps$rss,100*(4-caps$k))
close_value(caps$Q,caps$global_min)
close_value(abs(rot$Q-rot$global_min),abs(rot$gap))
stopifnot(sum(abs(rot$gap)<1e-6)==11,all(abs(rot$tight_gap)<1e-6))
types <- load_result("interferon_cells")
stopifnot(all(types$eligible==(types$minimum>=15)),sum(types$eligible)==6L,
          sum(types$cells[types$eligible])==23981L)
main <- load_result("interferon_main")
stopifnot(nrow(main)==1L,main$k_prediction==13L,main$k_support==16L,
          main$tucker=="12/3/4",main$screened=="13/3/4",main$cap==24L,
          main$genes==1000L)
within <- load_result("interferon_splits")
donors <- load_result("interferon_donors")
stopifnot(nrow(within)==12L,nrow(donors)==8L,
          !anyDuplicated(within$seed),all(sort(donors$held)==seq_len(8)))
for (rho in c(within$tucker,donors$tucker)) {
    dims <- as.numeric(strsplit(rho,"/",fixed=TRUE)[[1]])
    stopifnot(length(dims)==3L,all(dims>=1),all(dims^2<=prod(dims)))
}
measured <- function(a) sqrt(colMeans(a[,c("ByType","Shared","Prediction","Support","Tucker")]))
close_value(measured(within),c(.92825,.93146,1.13682,1.15383,1.10098),6e-5)
close_value(measured(donors),c(.95330,.95539,.95496,.95437,.95803),6e-5)
message("Tensor study, approximation bounds and validation summaries agree with the archived tables.")
