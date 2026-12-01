args <- commandArgs(TRUE)
stopifnot(length(args)==2)
lines <- readLines(args[1])
eval(parse(text=lines[seq_len(grep("^defs<-",lines)[1]-1L)]))
dat <- endpoint(dat, "SEER_original")
dat[, seer := cs_event]
dat[, biliary := endpoint(dat,"Common_biliary")$cs_event]
dat <- dat[age_years %between% c(65,84)]
dat[, band := ifelse(age_years<75,"65–74","75–84")]
keys <- unique(dat[,.(band,site_group)])[order(band,site_group)]
ids <- match(dat$patient_id,unique(dat$patient_id))
n <- max(ids)
groups <- lapply(seq_len(nrow(keys)),function(i) {
  idx <- which(dat$band==keys$band[i] & dat$site_group==keys$site_group[i])
  x <- dat[idx]
  time <- match(x$survival_time_months,sort(unique(x$survival_time_months)))
  list(ids=ids[idx], time=time, times=sort(unique(x$survival_time_months)), death=x$os_event, seer=x$seer,biliary=x$biliary)
})
estimate <- function(g,w) {
  w <- w[g$ids]
  sums <- rowsum(cbind(w,w*g$death,w*g$seer,w*g$biliary),g$time)
  risk <- rev(cumsum(rev(sums[,1])))
  keep <- g$times<=60 & risk>0
  haz <- sums[keep,2]/risk[keep]
  surv <- head(c(1,cumprod(1-haz)),-1)
  colSums(sums[keep,3:4,drop=FALSE] * (surv/risk[keep]))
}
statistics <- function(w) {
  m <- vapply(groups,estimate,numeric(2),w=w)
  as.vector(vapply(c(1,3),function(j) {
    a <- m[,j]; b <- m[,j+1]; rd <- b-a
    c(a[1],b[1],rd[1],a[2],b[2],rd[2],rd[2]-rd[1])
  },numeric(7)))
}
point <- statistics(rep(1,n))
for (i in 1:4) {
 g <- groups[[i]]
 x <- g$times[g$time]
 for (k in 1:2) {
  ev <- cbind(g$seer,g$biliary)[,k]
  status <- factor(ifelse(ev==1,1,ifelse(g$death==1,2,0)),levels=0:2)
  ref <- summary(survfit(Surv(x,status)~1),times=60,extend=TRUE)$pstate[1,2]
  stopifnot(abs(ref-estimate(g,rep(1,n))[k])<1e-10)
 }
}
set.seed(20261201)
draws <- replicate(2000,statistics(tabulate(sample.int(n,n,TRUE),nbins=n)))
stopifnot(all(is.finite(draws)))
fwrite(data.table(age=rep(c("65-74","75-84"),each=7),quantity=rep(c("SEER iCCA","SEER eCCA","SEER RD","Biliary iCCA","Biliary eCCA","Biliary RD","Paired change"),2),n_iCCA=rep(sapply(groups[c(1,3)],function(g) length(g$ids)),each=7),n_eCCA=rep(sapply(groups[c(2,4)],function(g) length(g$ids)),each=7),estimate=100*point,lower=100*apply(draws,1,quantile,.025),upper=100*apply(draws,1,quantile,.975)),args[2])
