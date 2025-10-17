profll <- function(x,y,r=range(x)){
	n <- 20
	stopifnot(length(x)==length(y))
	m <- numeric(n)
	dp <- 0.5*diff(r)/n
	p <- min(x)+dp
	print(dp)
	for (i in seq(n)){
		if (any((p-dp)<=x & x<(p+dp))){
			j <- which((p-dp)<=x & x<(p+dp))
			m[i] <- max(y[j])
		} else {
			m[i] <- 0
		}
		p <- p+2*dp
	}
	return(data.frame(x=seq(min(x),max(x),length.out=n),y=m))
}

pl_proff <- function(X,prior){
	L <- attr(X,"logLikelihood")
	for (i in seq(NCOL(X))){
		r <- 2*prior$stdv
		o <- order(X[,i])
		x <- X[o,i]
		l <- L[o]
		m <- profll(x,l)
		plot.new()
		plot.window(range(x),range(l))
		lines(m,xlab=colnames(X)[i],col="blue4")
		axis(1)
		axis(2,col.axis="blue4")
		mtext("prof-ll", side = 2, las=3, line=2, col="blue4")

		p <- seq(
			prior$mean[i]-2*prior$stdv[i],
			prior$mean[i]+2*prior$stdv[i],
			length.out=100
		)
		d <- dnorm(p,mean=prior$mean[i],sd=prior$stdv[i])
		plot.window(range(x),range(d))
		lines(p,d,col="green4")
		axis(4,col.axis="green4")
		mtext("prior density", side = 4, las=3, line=2, col="green4")
		legend("bottomright",legend=c("profile-l","prior"),lty=c(2,1))
	}
}


ml <- function(C,n=8){
	d <- dim(C)
	o <- order(C,decreasing=TRUE)
	I <- head(o,n)
	i <- ((I-1) %% d[1])+1
	j <- ((I-1) %/% d[1])+1
	return(data.frame(rows=i,cols=j))
}

if (all(c("x","prior") %in% ls())){
	png(file="prof-ll.png",width=4000,height=3000,res=200)
	par(
		mfrow=c(
			ceiling(sqrt(NCOL(x))),
			floor(sqrt(NCOL(x)))
		),
		mar=c(5, 4, 4, 4) + 0.1
	)
	pl_proff(x,prior)
	dev.off()
}
