function [g,uvw] = phaseLevels(Q,m)
F=exp(2i*pi/3*(0:2)'*[0 1 -1])/sqrt(3);
A=pagemtimes(pagemtimes(F,Q),F');
z=@(i,j) reshape(A(i,j,:),[],1);
tr=real(z(1,1)+z(2,2)+z(3,3))/3;
a=z(1,2); b=z(1,3); c=z(2,3);
f=@(u) tr+2/3*(real(a.*exp(1i*u))+abs(b+c.*exp(-1i*u)));
grid=(0:m-1)*2*pi/m;
[old,j]=max(f(grid),[],2);
cap=old+2/3*(abs(a)+abs(c))*(1-cos(pi/m));
t=(j-1)*2*pi/m;
left=t-2*pi/m;right=t+2*pi/m;
for l=1:20
    x=left+(right-left)/3;y=right-(right-left)/3;
    mask=f(x)<f(y);
    left(mask)=x(mask);right(~mask)=y(~mask);
end
u=(left+right)/2;
use=f(u)<old;u(use)=t(use);
for theta=[0 2*pi/3 -2*pi/3]
    take=f(theta)>f(u);
    u(take)=theta;
end
v=-angle(b+c.*exp(-1i*u));
val=f(u);
assert(all(val<=cap*(1+1e-11)))
g=sqrt(max(0,[old,val,cap]));
uvw=[mod(u+pi,2*pi)-pi,mod(v+pi,2*pi)-pi];
end
