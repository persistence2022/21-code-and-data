function Q=deviceDemand(p,om,k,d,w,N)
[~,U]=sectorGain(p,om,k,d,w,N);
f=w(:)+om*(-N:N);
Y=sqrt(p.b)*(p.kc+p.mc*f.^2)./(p.kc+k-(p.mi+2*p.mc)*f.^2+1i*d.*f).*U;
fn=@(x) reshape(vecnorm(x,2,2),numel(w),3);
Q=[1e6*fn(U),1e6*fn(Y),fn(p.kc*(sqrt(p.b)*U-Y)),p.mi*fn(f.^2.*Y),0.5*d.*fn(f.*Y).^2];
end
