function voronoi=voronoi(x_outer,y_outer,x_inner,y_inner)

range=3;%complexity
voronoi=zeros(2,length(x_outer));
c=1;
ni=length(x_inner);
% theta_previous=0.0;
for i=1:length(x_outer)
    x1=x_outer(i);
    y1=y_outer(i);
    min_x=0.0;
    min_y=0.0;
    min_d=1000.0;
    for j=1:5
        c1=i-range+j-1;
        if c1<1
            c1=ni+(i-range);
        end
        if c1>ni
            c1=c1-ni;
        end
        x2=x_inner(c1);
        y2=y_inner(c1);
        d=sqrt((x2-x1)*(x2-x1)+(y2-y1)*(y2-y1));
        %calculating nearest yellow cone
        if min_d>d
            min_d=d;
            min_x=x2;
            min_y=y2;
        end
    end
    x2=min_x;
    y2=min_y;

    mid_x=0.5*(x1+x2);
    mid_y=0.5*(y1+y2);
    voronoi(2,c)=mid_y;
    voronoi(1,c)=mid_x;
    c=c+1;
end

