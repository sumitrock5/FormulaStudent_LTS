function [psi0,K]=theta(x,y,s)
n=length(x);
psi0=zeros(1,n);
K = zeros(1,n);
clockwise=1;
for c=2:n
    x1=x(c);
    y1=y(c);
    
    x2=x(c-1);
    y2=y(c-1);

    delta_y=y1-y2;
    delta_x=x1-x2;

    psi=atan(delta_y/delta_x);
    if and(c==2,psi>psi0(c-1))
        clockwise=-1;
    end
    if clockwise==1
        if and(delta_y*delta_x>0,delta_x<0)
            psi=psi-pi;
        elseif and(delta_y*delta_x<0,delta_x<0)
            psi=psi-pi;
        elseif and(delta_y*delta_x>0,delta_x>0)
            psi=psi-2*pi;
        end
        if or(psi0(c-1)<-2*pi,and(psi0(c-1)<-1.5*pi,and(delta_y*delta_x<0,delta_x>0)))
            if abs(psi-psi0(c-1))>pi
                psi=psi-2*pi;
            end
        end
    end
    
    if clockwise==-1
        if and(delta_y*delta_x>0,delta_x<0)
            psi=psi+pi;
        elseif and(delta_y*delta_x<0,delta_x<0)
            psi=psi+pi;
        elseif and(delta_y*delta_x<0,delta_x>0)
            psi=psi+2*pi;
        
        end
        if or(psi0(c-1)>2*pi,and(psi0(c-1)>1.5*pi,and(delta_y*delta_x>0,delta_x>0)))
            if abs(psi-psi0(c-1))>pi
                psi=psi+2*pi;
            end
        end
    end
    
    if and(psi<-1.5*pi,psi0(c-1)>-0.5*pi)
        clockwise=-1;
        psi=atan(delta_y/delta_x);
    elseif and(psi>1.5*pi,psi0(c-1)<0.5*pi)
        clockwise=1;
        psi=atan(delta_y/delta_x);
    end
    
    psi0(c)=psi;
    
    K(c)=(psi0(c)-psi0(c-1))/(s(c)-s(c-1));
    
end
psi0=-psi0;
K=-K;
end
