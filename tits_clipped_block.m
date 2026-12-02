function U=tits_clipped_block(m,S,pr,c,t,a,eta)
p=m.p; pr=tits_nominal_context(pr);
lead=a(1,1);
U=zeros(size(S.x,1),p.Hor);
for j=1:p.Hor
    tj=t+(j-1)*p.T;
    U(:,j)=tits_inverse(m,S,c,pr,tj,a,eta,t+.8);
    [S,c,F]=tits_step(m,S,c,pr,tj,U(:,j),[lead lead]);
    a=F.ports(:,[2 4]);
end
end
