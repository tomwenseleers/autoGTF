test_that("a single Bernoulli contrast has an exact null expectation of one", {
    p0 <- .1
    p1 <- .99
    delta <- qlogis(p1)-qlogis(p0)
    expect_false("bestrankGTF" %in% getNamespaceExports("autoGTF"))
    expect_false(exists("bestrankGTF", asNamespace("autoGTF"), inherits = FALSE))
    obj <- structure(list(model="cp", k=1L, dims=rep(2L,3), d=delta,
        a=0, offset=qlogis(p0), trials=1, family=binomial(),
        ncores=1L, dispersion=1, factors=rep(list(matrix(c(1,0))),3)),
        class="autoGTF")
    calc <- function(r) {
        y <- array(0,obj$dims)
        y[1] <- r
        validate_terms(obj,y)
    }
    z <- do.call(rbind,lapply(0:1,calc))
    p <- dbinom(0:1,1,p0)
    expect_equal(z$e_value,dbinom(0:1,1,p1)/p)
    expect_equal(sum(p*z$e_value),1)
    expect_equal(z$log_e,z$gain/2)
    expect_lt(z$gain[1],0)
    expect_equal(z$p_value,pmin(1,1/z$e_value))
    expect_equal(sum(p[z$confirmed]),0)
    # The former chi-squared reference would reject with probability 0.1.
    old <- pchisq(pmax(0,z$gain),df=1,lower.tail=FALSE)
    expect_equal(sum(p[old <= .05]),.1)
})

test_that("crossed matches have an exact, computable CP error curve", {
    for (m in 2:5) {
        y <- array(10*diag(m*m),rep(m,4))
        ks <- 0:(m^2)
        cuts <- list(1L,2L,3L,4L,1:2,c(1,3),c(1,4),3:4)
        d <- cp_error_bound(y,ks,cuts)
        expect_equal(d$rss_lower,100*(m^2-ks))
        expect_equal(cp_error_bound(y,ks)$rss_lower,d$rss_lower)
        expect_equal(cp_error_bound(y,m,as.list(1:4))$rss_lower,0)
        z <- cp_rank_lower(y,.1,.05,cuts)
        expect_equal(z$lower,m*m)
        expect_equal(nrow(z$details),7)
        expect_equal(z$confidence,.95)
        expect_equal(cp_rank_lower(y,100,.05,cuts)$lower,0)
    }
    expect_error(cp_rank_lower(y,0))
    expect_error(cp_rank_lower(y,1,1))
    expect_error(cp_error_bound(y,c(1,1)))
    y <- array(10*diag(4),rep(2L,4L))
    for (k in 1:4) {
        fit <- gtf(y,max_rank=k,ic="support",dispersion=1,ncores=1)
        expect_equal(fit$k,k)
        expect_equal(sum((y-predict(fit))^2),cp_error_bound(y,k,list(1:2))$rss_lower,tolerance=1e-6)
    }
    y[1] <- NA
    expect_error(cp_error_bound(y,0))
    expect_error(cp_rank_lower(y,.1))
})

test_that("tensor offsets, trial totals and denominator restrictions are explicit", {
    obj <- structure(list(model="cp",k=1L,dims=c(2,2,2),d=.8,a=0,offset=.9,
        trials=2,family=binomial(),ncores=1L,dispersion=1,
        factors=rep(list(matrix(c(1,.5))),3)),class="autoGTF")
    y <- array(c(.5,0,1,.5,.5,1,NA,0),obj$dims)
    e <- predict(obj,type="link")-.9
    z <- validate_terms(obj,y,offset=0)
    expect_equal(z$log_e,sum(dbinom(2*y,2,plogis(e),log=TRUE)-dbinom(2*y,2,.5,log=TRUE),na.rm=TRUE))
    expect_error(validate_terms(obj,y,trials=1))
    expect_error(validate_terms(obj,y,null="conditional"))
    obj$model <- "tucker"
    expect_error(validate_terms(obj,y))
})

test_that("the prediction crossing uses the fixed dimension correction", {
    for (dims in list(c(5,5),c(3,10),rep(2,4),c(3,10,5,9,8))) for (code in c(0,.5,8)) {
        s <- tensor_prediction_threshold(dims,code)
        edge <- sum(sqrt(dims))^2
        price <- function(x) tensor_component_price(dims,x,code=code)$component
        expect_gt(s,edge)
        expect_equal(price(s),s)
        expect_equal(price(edge/2),2*(edge+code))
        expect_lt(price(2*s),s)
        expect_gt(price(1e8),2*(sum(dims)+code))
    }
    expect_equal(tensor_prediction_threshold(c(3,3)),16)
    expect_lt(tensor_component_price(rep(2,4),100)$component,40)
    expect_error(tensor_prediction_threshold(3))
    expect_error(tensor_prediction_threshold(c(2,2),-1))
})

test_that("Tucker offsets are respected for full, sliced and deferred prediction", {
    set.seed(631)
    off <- array(rnorm(120),c(4,5,6))
    signal <- outer(outer(c(1,2,3,4),seq_len(5)), c(-1,1,-1,1,-1,1))
    y <- off+signal
    for (mat in c(TRUE,FALSE)) {
        fit <- gtf(y,model="tucker",offset=off,dispersion=1,materialize=mat)
        expect_equal(predict(fit),y,tolerance=1e-8)
        expect_equal(predict(fit,indices=list(2:3,NULL,1:3)),y[2:3,,1:3],tolerance=1e-8)
    }
    expect_error(gtf(y,model="tucker",offset=matrix(0,4,5)))
    expect_error(gtf(y,dispersion=0))
})
