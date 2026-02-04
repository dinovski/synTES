####################################################
#    Arguments for the function, optimal.trend.test:          #
#     case: the numbers of cases (a vector of length 3)       #
#     control: the numbers of controls (a vector of length 3)    #
#     RR: mean genetic effect(s)                         #
#     cv.RR: coefficient(s) of variation of the genetic effects    #
#     gamma: genetic model parameter(s) (default=0.5)      #
#     q: allele frequenc(ies) (default=0.5)                  #
#     HWD: Hardy‐Weinberg disequilibrium coefficient(s)     #
#          in the non‐diseased population (default=0)       #
#     coef.opt: directly inputting the optimal coefficient(s)    #
#             (default=NULL)                          #
#     w: weight(s) (default=1)                           #
#####################################################
#https://www.nature.com/articles/srep27821

##optimal coefficient depends on the effect of the study gene (mean RR, variability CVRR and genetic model γ)
## and on the underlying population (allele frequency q and Hardy-Weinberg disequilibrium coefficient Δ)

optimal.trend.test=function(case, control, RR, cv.RR, gamma=0.5, q=0.5, HWD=0, coef.opt=NULL, w=1) {
    
    N1=sum(case)   
    N0=sum(control)
    NT=N1+N0
    total=case+control
    tot.prop=total/NT
    cscndiff.vector=case/N1 - control/N0
    mean.y=N1/NT
    var.y= N1*N0/NT/NT
  
    y.vector=matrix(c(rep(1,case[1]), rep(0,control[1]),
        rep(1,case[2]), rep(0,control[2]),
        rep(1,case[3]), rep(0,control[3])), NT,1)
  
    y.stand=(y.vector - mean.y)/sqrt(var.y)
    len=length(coef.opt)

    if (len==0) {
      len=length(cv.RR)*length(RR)*length(q)*length(HWD)*length(gamma)*length(w)
      cv.RR=rep(cv.RR, length=len)
      RR=rep(RR, length=len)
      q=rep(q, length=len)
      HWD=rep(HWD, length=len)
      gamma=rep(gamma, length=len)
      coef.opt=1:len
    
      for (j in 1:len) {
        fcn= c( (1 - q[j])^2, 2*q[j]*(1 - q[j]), q[j]^2) + c(HWD[j], -2*HWD[j], HWD[j])
        p=q[j]*RR[j] / ( 1 - q[j] + q[j]*RR[j])
        delta=( p*(1 - p)*cv.RR[j] )^2
        odds=q[j]/(1 - q[j])
        d.RR= (1 - p)^(-2) /odds
        dd.RR= 2 *(1 - p)^(-3) /odds
        F=fcn*c(1, RR[j]^(2*gamma[j]), RR[j]^2)
        d.F= fcn*c(0, 2*gamma[j]* RR[j] ^( 2*gamma[j] - 1) * d.RR, 2*RR[j] * d.RR )
        dd.F= fcn*c(0, 2*gamma[j]*( 2*gamma[j] - 1) * RR[j] ^( 2*gamma[j] - 2) * d.RR^2 + 2*gamma[j]* RR[j] ^( 2*gamma[j] - 1) * dd.RR, 2* d.RR^2 + 2*RR[j] * dd.RR )
        
        G=sum(F)
        d.G=sum(d.F)
        dd.G=sum(dd.F)
        dd.F_G=dd.F/ G - F*dd.G/ G^2 - 2*d.F*d.G/ G^2 + 2*F*d.G^2/ G^3
      
        fcs=F/G + dd.F_G/2 * delta
        freq=(N1*fcs + N0*fcn)/NT
        dif=fcs - fcn
        coef.opt[j]= (dif[2]/freq[2] - dif[1]/freq[1]) / (dif[3]/freq[3] - dif[1]/freq[1])
        }
    }

    w=rep(w, length=len)
    w=w/sum(w)
    stat.optimal=1:len
    x.stand=matrix(0,NT,len)
  
    for (j in 1:len) {
      coefx=c(0, coef.opt[j], 1)
      coefx.sq=coefx^2
      mean.x=crossprod(coefx, tot.prop)
      var.x=crossprod(coefx.sq, tot.prop) - mean.x ^2   
      cscndiff=crossprod(coefx, cscndiff.vector)   
      stat.optimal[j]=N1*N0/NT* cscndiff^2 / var.x   
      coefx.stand=(coefx - mean.x)/sqrt(var.x)
      x.stand[,j]=matrix(   
              c(rep(coefx.stand[1], total[1]),   
                rep(coefx.stand[2], total[2]),
                rep(coefx.stand[3], total[3])),
                NT, 1)   
    }
    Ker=x.stand %*% diag(w) %*% t(x.stand) / NT
    Qform=t(y.stand) %*% Ker %*% y.stand
    lambda=eigen(Ker)$values[1:2]
    moment.1=sum(lambda)
    moment.2=sum(lambda^2)
    moment.3=sum(lambda^3)
    freedom=moment.2^3 / moment.3^2
    p.value.optimal=1 - pchisq(stat.optimal, df=1)
    p.value.mix=1 - pchisq((Qform - moment.1) * sqrt(freedom/moment.2) + freedom, df=freedom )
    coef5= c(0,0.5,1)
    coef5.sq=coef5^2
    mean.5=crossprod(coef5, tot.prop)
    var.5=crossprod(coef5.sq, tot.prop) - mean.5 ^2   
    cscndiff=crossprod(coef5, cscndiff.vector)   
    stat.Armitage=N1*N0/NT* cscndiff^2 / var.5   
    p.value.Armitage=1 - pchisq(stat.Armitage, df=1)
  
    RESULTS=list( Optimal.Coefficients=coef.opt,   
                Optimal.Trend.Tests=p.value.optimal,
                Summary.Test=p.value.mix,   
                Cochran.Armitage.Trend.Test=p.value.Armitage)
  
    return(RESULTS)
}
