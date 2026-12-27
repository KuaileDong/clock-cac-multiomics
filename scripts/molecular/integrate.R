source('scripts/molecular/plotRNA.R')
x=both('EWAS');x[,score:=-log10(p)]
u=x[,.(len=max(coord)),by=chr][order(chr)];u[,offset:=cumsum(as.numeric(len))-len];x=merge(x,u,by='chr');x[,mb:=(offset+coord)/1e6]
x[,bin:=floor(mb*2)];v=x[order(-score),.SD[1],by=.(task,bin)]
a=ggplot(v,aes(mb,score,colour=factor(chr%%2)))+geom_point(size=.4)+scale_color_manual(values=c(navy,teal),guide='none')+facet_grid(task~.)+scale_x_continuous(guide=guide_axis(n.dodge=2),breaks=(u$offset+u$len/2)/1e6,labels=u$chr)+geom_hline(yintercept=-log10(.05/469251),color=red,linetype=2)+labs(x='Autosome',y='−log10 P',title='Genome-wide scan   /   strongest CpG per 500 kb')
qq=x[order(p),.(obs=score,ex=-log10((seq_len(.N)-.5)/.N)),by=task];qq=qq[, .SD[unique(round(exp(seq(0,log(.N),length.out=500))))],by=task]
b=ggplot(qq,aes(ex,obs,colour=task))+geom_abline(slope=1,intercept=0,col=gray)+geom_line()+scale_color_manual(values=pal)+labs(title='Quantile check',x='Expected −log10 P',y='Observed −log10 P',colour=NULL)
export((a+b+plot_layout(widths=c(2.3,1)))+plot_annotation(tag_levels='A'),'F11_EWAS',10.5,4.3)
v=both('joint')
A=lapply(names(ids),function(k){
 u=v[task==k]
 ggplot(u,aes(M,R))+geom_bin_2d(bins=65)+scale_fill_gradient(low='#EBF4F3',high=navy,trans='sqrt',breaks=scales::breaks_pretty(n=3),labels=scales::label_number(scale_cut=scales::cut_short_scale()))+geom_vline(xintercept=0,col=red,linewidth=.3)+geom_hline(yintercept=0,col=red,linewidth=.3)+labs(x='Methylation coefficient',y='RNA coefficient',title=k,fill='Pairs')
})
export(wrap_plots(A)+plot_annotation(tag_levels='A'),'F12_joint',8.2,4.5)
w=rbindlist(lapply(c('MESA','PESA'),function(k)fread(paste0(o,'rep_',k,'.csv'))[,cohort:=k]))
w[,status:=ifelse(rep*r>0&repQ<.05,'Same sign, q < .05','Other')]
p=ggplot(w,aes(r,rep,colour=status))+geom_abline(slope=1,intercept=0,linetype=2,color=gray)+geom_hline(yintercept=0,col=gray)+geom_vline(xintercept=0,col=gray)+geom_point(size=1.7,alpha=.78)+geom_text_repel(data=w[status!='Other'][order(repQ),head(.SD,4),by=cohort],aes(label=gene),seed=7,size=3)+facet_wrap(~cohort)+scale_colour_manual(values=c(gray,teal))+labs(x='Development partial correlation',y='Replication partial correlation',title='Clock CpG–expression associations',colour=NULL)
export(p,'F13_replication',8,4.3)
at=fread(paste0(o,'ATAC_overlap.csv'));pe=fread(paste0(o,'ATAC_RNA.csv'));eq=fread(paste0(o,'eQTM.csv'))
link=merge(merge(at,eq,by=c('id','gene')),pe[,.(peak,gene,peak_r=r,peak_q=FDR)],by=c('peak','gene'))
write(link,'linked_peaks');print(link[FDR<.05&peak_q<.05,.N])
a=ggplot(link,aes(r,peak_r))+geom_bin_2d(bins=60)+scale_fill_gradient(low='#EBF4F3',high=navy,trans='sqrt',breaks=scales::breaks_pretty(n=3),labels=scales::label_number(scale_cut=scales::cut_short_scale()))+labs(x='CpG–RNA partial r',y='Peak–RNA partial r',title='Independent chromatin evidence',fill='Links')
v=x[task=='Presence'&id%in%at$id];v[,open:=id%in%at[peak>=0,id]]
b1=v[,.(fraction=mean(open),n=.N),by=island];write(b1,'island')
b=ggplot(b1,aes(fraction,reorder(island,fraction)))+geom_col(fill=teal,width=.58)+scale_x_continuous(labels=scales::label_percent())+labs(x='CpGs overlapping a PBMC peak',y=NULL,title='CpG island context')
export((a+b)+plot_annotation(tag_levels='A'),'F14_ATAC',8.5,4.2)
ig=fread(paste0(o,'IG.csv'))[type=='M'];v=merge(x,ig,by.x='id',by.y='feature')
v[,importance:=ifelse(task=='Presence',prob,severity)]
u=v[,.(n=.N,rho=cor(importance,abs(t),method='spearman'),p=cor.test(importance,abs(t),method='spearman',exact=FALSE)$p.value),by=task];print(u);write(u,'importance_overlap')
write(v,'model_EWAS')
capture.output(sessionInfo(),file=paste0(o,'R_environment.txt'))
b1=merge(w[cohort=='MESA'&status!='Other',.(id,gene,r,holdout=rep,qH=repQ)],w[cohort=='PESA'&status!='Other',.(id,external=rep,qE=repQ)],by='id')
write(b1,'replicated10')
z=melt(b1,id.vars=c('id','gene'),measure.vars=c('r','holdout','external'));z[,label:=paste(gene,id,sep='   ')]
z[,n:=c(943,198,391)[as.integer(variable)]]
z[,lo:=tanh(atanh(value)-1.96/sqrt(n-3-ifelse(n==391,3,ifelse(n==198,19,18))))]
z[,hi:=tanh(atanh(value)+1.96/sqrt(n-3-ifelse(n==391,3,ifelse(n==198,19,18))))]
z[,sample:=factor(variable,labels=c('Development','MESA subset','PESA'))]
p=ggplot(z,aes(value,reorder(label,value),color=sample))+geom_vline(xintercept=0,linetype=2,colour=gray)+geom_segment(aes(x=lo,xend=hi,yend=reorder(label,value)))+geom_point(size=2)+facet_grid(.~sample)+scale_x_continuous(breaks=c(-.6,-.3,0,.3))+scale_color_manual(values=c(navy,teal,red),guide='none')+labs(title='Concordant clock CpG–RNA pairs',x='Partial correlation with nominal 95% CI',y=NULL)
export(p,'F15_concordance',9,4.7)
