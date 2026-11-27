function timestamp=laptime(path,Ux)
s=path.s;

t=0;
n=length(s);
timestamp=zeros(n,1);
for c=2:n
    delta_s=s(c)-s(c-1);
    t=t+delta_s/Ux(c);
    timestamp(c)=t;
end
