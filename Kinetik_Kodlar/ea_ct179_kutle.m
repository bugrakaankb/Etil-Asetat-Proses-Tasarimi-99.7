function t=ea_ct179_kutle(F,d)
% Required mass at fixed feed; zero net rate is an asymptotic limit.
c=d.cat; F=F(:); k=c.A.*exp(-c.E/(c.R*(273.15+d.Tr)));
x=@(s)(F+[-1;-1;1;1]*s)/sum(F);
rate=@(y)k(1)*y(1)^1.5*y(2)-k(2)*y(3)*y(4);
net=@(s)rate(x(s));
limit=fzero(net,[-min(F(3:4)) min(F(1:2))])/F(2);
X=[.50;.70;.75;.77745]; W=inf(size(X));
for j=find(X<limit)'
 W(j)=integral(@(s)arrayfun(@(a)1/(3600*net(a)),s),0,X(j)*F(2));
end
t=table(X,W,W/c.loading_kg_m3,repmat(limit,size(X)), ...
 'VariableNames',{'X_EtOH','W_required_kg','V_required_m3','X_limit'});
end
