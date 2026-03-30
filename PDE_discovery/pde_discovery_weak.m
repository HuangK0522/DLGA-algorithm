clear all;close all;

vs = 0.005;
Rhos =1400;
fnameslurry = ['./slurryheight-vs',num2str(vs),'-rho',num2str(Rhos),'.dat'];
fnamesandbed = ['./sandbedheight-vs',num2str(vs),'-rho',num2str(Rhos),'.dat'];
hs = load(fnameslurry);
hb = load(fnamesandbed);
hs = hs/25;
hb = hb/25;
nx = length(hs(1,:));
nt = length(hb(:,1));
Cin = 0.2;
Cmax = 0.5*1;
Uin = 0.1;
xcoeff = 0.04;
tcoeff = ((3e-3^2)/12*9.81*Cin*(Rhos-1000)/1000)/(4e-6)/25;
dx = 1*xcoeff; 
dt = 4*tcoeff;

nxs = 4; nxe = 590;
nts = 10; nte = 990;

idxx = nxs:nxe; idxt = nts:nte;
hs2 = hs(idxt,idxx);
hb2 = hb(idxt,idxx);

hsx = (hs(idxt,idxx+1)-hs(idxt,idxx-1))/(2*dx); 
hbx = (hb(idxt,idxx+1)-hb(idxt,idxx-1))/(2*dx); 
hst = (hs(idxt+1,idxx)-hs(idxt-1,idxx))/(2*dt);
hbt = (hb(idxt+1,idxx)-hb(idxt-1,idxx))/(2*dt);
% hbx = 0;
% hbt = 0;
% hsb2 = 0;
lhs = Cin*(hst-hbt)+Cmax*(hbt);%+0.0025/(tcoeff*25)*Cin.*(hs2>4e-2);
%lhs = flipud(cumsum(flipud(lhs'*dx)))';

f1 = Cin*(hs2-hb2).*(1-hs2)./(1-hb2).*(hsx);%-(exp(0.5*hbx)-1)
f2 = Cin*Uin*(hs2-hb2)./(1-hb2)/(tcoeff*25);

nxf = length(f1(1,:)); ntf = length(f1(:,1));
Df1x = (f1(:,2:nxf)-f1(:,1:nxf-1))/dx;
Df2x = (f2(:,2:nxf)-f2(:,1:nxf-1))/dx;

lhs = lhs(:,1:length(lhs(1,:))-1);

figure (1);
surf(lhs); shading interp;
figure (2);
surf(Df1x); shading interp;
figure (3);
surf(Df2x); shading interp;

for i=1:nte-nts+1
    %A = [f1(i,:)',f2(i,:)'];
    A = [Df1x(i,:)',Df2x(i,:)'];
    b = lhs(i,:)';
    
    coeff(i,:) = (A'*A)\(A'*b);
end

% for i=1:nte-nts+1
%     A = [(Df1x(i,:))'];
%     b = lhs(i,:)'-Df2x(i,:)';%;
%     
%     coeff(i,2) = (A'*A)\(A'*b);
% end
% coeff(:,1) = 1;

dt = dt/tcoeff;
figure (4);
plot(nts*dt:dt:nte*dt,coeff(:,1),'k','linewidth',3);
hold on;
plot(nts*dt:dt:nte*dt,coeff(:,2),'b','linewidth',3);
%axis([0,nte*dt,-0,1.1]);

figure (5);
plot(nts*dt:dt:nte*dt,mean(abs(Df1x')),'r','linewidth',3);
hold on;
plot(nts*dt:dt:nte*dt,mean(abs(Df2x')),'k','linewidth',3);






