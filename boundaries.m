function [win,wout]=boundaries(x,y,inner,outer)
n=length(x);

win=zeros(n,1);
wout=zeros(n,1);
inner_x=inner(1,:);
inner_y=inner(2,:);
% plot(inner_x,inner_y)
% scatter(inner_x,inner_y)
% hold on
outer_x=outer(1,:);
outer_y=outer(2,:);
% plot(outer_x,outer_y)
% scatter(outer_x,outer_y)
% scatter(x,y)
% plot(x,y)
% axis equal
% hold off
ni=length(inner_x);
no=length(outer_x);
% pos=zeros(n,1);
% psi_prev=0.0;
% psi_1=0;
for c=1:n
    x1=x(c);
    y1=y(c);
    min_d=1000.0;
    range=20;
    for j=1:ni
        %c2=c-range+j-1;
        c2=j;
        if c2<1
            c2=ni+(c-range);
        end
        if c2>ni
            c2=c2-ni;
        end
        xi=inner_x(c2);
        yi=inner_y(c2);
        d=sqrt((xi-x1)*(xi-x1)+(yi-y1)*(yi-y1));
        if min_d>d
            min_d=d;
        end
    end
    win(c)=min_d;
    min_d=1000.0;
    for j=1:no
        %c2=c-range+j-1;
        c2=j;
        if c2<1
            c2=no+(c-range);
        end
        if c2>no
            c2=c2-no;
        end
        xo=outer_x(c2);
        yo=outer_y(c2);
        d=sqrt((xo-x1)*(xo-x1)+(yo-y1)*(yo-y1));
        if min_d>d
            min_d=d;
        end
    end
    wout(c)=min_d;
%     if c>1
%         x2=x(c-1);
%         
%         y2=y(c-1);
%         
%         s(c)=sqrt((x1-x2)*(x1-x2)+(y1-y2)*(y1-y2))+s(c-1);
%         delta_y=y1-y2;
%         delta_x=x1-x2;
%         psi=atan(delta_y/delta_x);
%         
% %         if psi<0
% %             psi_1=pi+psi;
% %         end
%         
%         if and(delta_y*delta_x>0,delta_x<0)
%             psi=psi-pi;
%         elseif and(delta_y*delta_x<0,delta_x<0)
%             psi=psi+pi;
%         end
%         
%         
%         psi0(c)=psi;
% %         if c>2
% %             delta_y2=y2-y(c-2);
% %             delta_x2=x2-x(c-2);
% %             psi_prev=atan(delta_y2/delta_x2);
% %         end
%         delta_psi(c)=psi-psi_prev;
%         if delta_psi(c)>pi
%             delta_psi(c)=delta_psi(c)-2*pi;
%         end
%         if delta_psi(c)<-pi
%             delta_psi(c)=delta_psi(c)+2*pi;
%         end
% %         if(delta_psi(c)<-pi/2)
% %             delta_psi(c)=pi+delta_psi(c);
% %         end
% %         if(delta_psi(c)>pi/2)
% %             delta_psi(c)=delta_psi(c)-pi;
% %         end
%         pos(c)=abs(delta_psi(c)-delta_psi(c-1))>0.001;
%         delta_s=sqrt(delta_x*delta_x+delta_y*delta_y);
%         K(c)=delta_psi(c)/delta_s;
%         psi_prev=psi;
%         
%         
% 
%     end
end
% psi0(1)=0;
% psi0=-psi0;
% K=-K;