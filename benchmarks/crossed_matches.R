# A CP benchmark adapted from the crossed target in Pengbin Feng,
# arXiv:2612.21913, sections 12.7 and 13.2. The CP error derivation is
# independent of Feng's two-branch approximation theorem.
# From the repository root, run Rscript --vanilla benchmarks/crossed_matches.R
suppressPackageStartupMessages(library(autoGTF))
out <- file.path("benchmarks","results")
dir.create(out,showWarnings=FALSE,recursive=TRUE)
unfold <- function(Y, A) {
    d <- dim(Y)
    matrix(aperm(Y, c(A, setdiff(seq_along(d), A))), nrow=prod(d[A]))
}
cuts <- list(c(1L), c(2L), c(3L), c(4L), 1:2, c(1L,3L), c(1L,4L))
names(cuts) <- c("1","2","3","4","12","13","14")
# The maximum across cuts of the discarded squared singular values
# lower-bounds the absolute squared error at each CP rank.
lower_errors <- function(Y, ks, cuts) {
    stopifnot(all(is.finite(Y)), all(ks >= 0), all(ks == floor(ks)))
    bounds <- vapply(cuts, function(A) {
        s <- svd(unfold(Y, A), nu = 0L, nv = 0L)$d
        vapply(ks, function(k) sum(s[seq_along(s)>k]^2), numeric(1L))
    }, numeric(length(ks)))
    if (length(ks)==1L) return(max(bounds))
    apply(bounds, 1, max)
}
crossed <- function(d, a = 1) {
    stopifnot(d >= 2, d == floor(d), a > 0)
    array(a*diag(d*d), dim=rep(d,4L))
}
for (d in 2:5) {
    a <- 10
    Y <- crossed(d,a)
    ranks <- vapply(cuts, function(A) qr(unfold(Y,A))$rank, integer(1L))
    expected <- c(rep(d,4),d^2,1,d^2)
    stopifnot(all(ranks == expected))
    ks <- 0:(d^2)
    bound <- cp_error_bound(Y,ks,cuts)$rss_lower
    stopifnot(max(abs(bound-lower_errors(Y,ks,cuts))) < 1e-8)
    # Each nonzero diagonal entry equals a times a distinct coordinate
    # product e_i (x) e_j (x) e_i (x) e_j. Retaining k such entries gives
    # the explicit CP upper bound for both signed and nonnegative factors.
    fit <- Y*0
    rss <- numeric(length(ks))
    spots <- which(Y != 0)
    for (k in ks) {
        if (k > 0) fit[spots[k]] <- a
        rss[k+1] <- sum((Y-fit)^2)
    }
    stopifnot(max(abs(bound-rss))<1e-8, max(abs(rss-a^2*(d^2-ks)))<1e-8)
    cat("d =",d,"| matrix ranks at all 7 cuts\n")
    print(ranks)
}
# Complete Gaussian CP, fixed unit dispersion, no intercept, no main
# effects, no sparsity, analytic support criterion, full participation.
d <- 2L
a <- 10
Y <- crossed(d, a)
alpha <- 0.05
d1 <- sum(dim(Y))
E0 <- sum(sqrt(dim(Y)))^2
R0 <- E0 - d1
lambda <- (sqrt(E0)+sqrt(2*log(1/alpha)))^2
ks <- 0:(d^2)
rss <- lower_errors(Y, ks, cuts)
Q <- rss+ks*lambda
print(data.frame(k=ks, minimum_RSS=rss, minimum_Q=Q), row.names=FALSE)
stopifnot(which.min(Q)-1 == 4L)
# Fixed-dimension prediction penalty, using the squared strength of one of these four
# components. The scalar price alone gives no rank-selection guarantee.
strength <- a^2
g <- max(R0,strength-d1)
tau <- (g + sqrt(max(0,g^2-R0^2)))/2
pred <- 2*d1+R0^2/tau
cat("Prediction penalty at strength 100 =",pred,
    "| sum of dimension and edge =",d1+E0,"\n")
stopifnot(pred >= 2*d1, pred <= 2*E0, pred < d1+E0)

# The scalar crossing survives the correction. Here d1, E0 and C are
# fixed. Qpred(S) is nonincreasing and is 2(E0+C) whenever S <= E0.
# At S* = Qpred(S*) > E0, g* = S* - d1 = tau* + R0^2/(4*tau*).
# Substitution gives tau*^2-(d1+2*C)tau*-3*R0^2/4 = 0.
crossing <- function(d1, E0, C=0) {
    stopifnot(d1>0, E0>d1, C>=0)
    R0 <- E0-d1
    tstar <- ((d1+2*C)+sqrt((d1+2*C)^2+3*R0^2))/2
    sstar <- 2*(d1+C)+R0^2/tstar
    qpred <- function(s) {
        g <- max(R0,s-d1)
        2*(d1+C)+2*R0^2/(g+sqrt(max(0,g^2-R0^2)))
    }
    numer <- uniroot(function(s) s-qpred(s), c(E0,2*(E0+C)),tol=1e-11)$root
    stopifnot(sstar>E0, abs(numer-sstar)<1e-7, abs(qpred(sstar)-sstar)<1e-7)
    sstar
}
cat("Scalar crossing for fixed dimensions =",crossing(d1,E0),"\n")
for (M in 2:8) for (a0 in c(1,2,7,30)) for (code in c(0,0.5,10)) {
    q <- crossing(M*a0,M^2*a0,code)
    stopifnot(abs(tensor_prediction_threshold(rep(a0,M),code)-q)<1e-7)
    if(M==2 && code==0) stopifnot(abs(q-16*a0/3)<1e-7)
}

check_gtf <- function() {
    print(tensor_component_price(dim(Y), strength, ic="prediction"))
    stopifnot(abs(tensor_component_price(dim(Y),strength,ic="prediction")$component-pred)<1e-9,
              abs(tensor_component_price(dim(Y),strength,ic="support")$component-lambda)<1e-9)
    fit_one <- function(Y,cap,init=NULL,lambda=lambda0,target=Q,tight=FALSE) {
        set.seed(20261222)
        fit <- gtf(Y, family=gaussian(), model="cp", ic="support",
               intercept=FALSE, center=FALSE, dispersion=1, nonnegative=FALSE,
               sparse=FALSE, alpha=.05, max_rank=cap, ncores=1L, init=init,
               sweeps=if(tight) 150L else NULL, tol=if(tight) 1e-12 else 1e-6)
        err <- sum((Y-predict(fit,type="response"))^2)
        score <- err+lambda*fit$k
        global <- min(target[seq_len(cap+1L)])
        data.frame(cap=cap,k=fit$k,rss=err,Q=score,global_min=global,gap=score-global)
    }
    lambda0 <- lambda
    cat("Results from autoGTF\n")
    results <- do.call(rbind,lapply(1:4,function(k) fit_one(Y,k)))
    print(results, row.names=FALSE)
    stopifnot(max(abs(results$gap)) < 1e-6)
    A <- diag(d)[,rep(seq_len(d),d),drop=FALSE]
    B <- diag(d)[,rep(seq_len(d),each=d),drop=FALSE]
    init <- list(factors=list(A,B,A,B),d=rep(a,d^2))
    cat("Starting the solver at a known optimal factorisation\n")
    warm <- fit_one(Y,4L,init)
    print(warm,row.names=FALSE)
    stopifnot(abs(warm$gap)<1e-6)
    # Stress check. Orthogonal mode rotations leave the sharp
    # lower bound unchanged, while removing the coordinate-sparse pattern.
    variants <- list(ik_jl=1:4,ij_kl=c(1,3,2,4),il_jk=c(1,2,4,3))
    more <- list()
    for (m in 2:4) {
        set.seed(14000L+m)
        mat <- function() qr.Q(qr(matrix(rnorm(m^2),m,m)))
        # Crossed products of orthogonal matrices have m^2 unit singular
        # values across the 12|34 cut. Their m^2 coordinate CP terms can
        # be rotated mode by mode to attain the same approximation error.
        for (rotated in c(FALSE,TRUE)) {
            Z <- if (!rotated) crossed(m,20) else
                20*array(kronecker(mat(),mat()),dim=rep(m,4))
            lam <- (4*sqrt(m)+sqrt(2*log(1/alpha)))^2
            target <- 400*(m^2-(0:(m^2)))+lam*(0:(m^2))
            for (nm in names(variants)) {
                YY <- aperm(Z,variants[[nm]])
                stopifnot(max(abs(lower_errors(YY,0:(m^2),cuts)+
                                  lam*(0:(m^2))-target))<1e-7)
                check <- fit_one(YY,m^2,lambda=lam,target=target)
                repeat_fit <- fit_one(YY,m^2,lambda=lam,target=target,tight=TRUE)
                check$tight_k <- repeat_fit$k
                check$tight_gap <- repeat_fit$gap
                more[[length(more)+1L]] <- data.frame(m=m,pair=nm,rotated=rotated,check)
            }
        }
    }
    additional <- do.call(rbind,more)
    cat("Complete results for three pairings, amplitude 20, full rank cap\n")
    print(additional,digits=6,row.names=FALSE)
    stopifnot(all(additional$gap > -1e-6),all(additional$tight_gap > -1e-6))
    cat("At default and tighter settings, counts with correct k:\n")
    print(c(default=sum(additional$k==additional$cap),
            tight=sum(additional$tight_k==additional$cap)))
    cat("At default and tighter settings, maximum absolute gaps:\n")
    print(c(default=max(abs(additional$gap)),tight=max(abs(additional$tight_gap))))
    cat("Tighter tolerances. Exact to absolute tolerance 1e-6:",
        sum(abs(additional$tight_gap)<=1e-6),"of",nrow(additional),"stress checks.\n")
    cat("Exact to absolute tolerance 1e-6:",sum(additional$gap<=1e-6),
        "of",nrow(additional),"stress checks.\n")
    write.csv(results,file.path(out,"crossed_caps.csv"),row.names=FALSE)
    write.csv(additional,file.path(out,"crossed_rotations.csv"),row.names=FALSE)
    stopifnot(all(additional$tight_k==additional$cap),max(abs(additional$tight_gap))<1e-6)
}
check_gtf()
cat("All checks passed.\n")
