function s=finding_s(x,y)
s=zeros(1,length(x));
for c=2:length(x)
    x2=x(c);
    y2=y(c);
    x1=x(c-1);
    y1=y(c-1);
    s(c)=sqrt((x1-x2)*(x1-x2)+(y1-y2)*(y1-y2))+s(c-1);
end
