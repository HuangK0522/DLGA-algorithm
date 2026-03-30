clear all;
close all;
global Lx Nx Dx Ly Ny Dy lap
global Cin Clim Uin Ux Uy dt t_end
global T time Umax hb uset
global tcoeff xcoeff velcoeff


%close all;
%Grid
lap = 3;
%Initial
Cin = 1; Uin = 0;
Ux = 0; Uy = 0;
Clim = 1;


H = 50;
Visc = 4e-6;
Rhos = 1.5e3; Rhol = 1e3;
width = 3e-3;
uset = 0.01;
tcoeff = (9.81*0.2*(Rhos-Rhol)/Rhol*width^2/12)/Visc/H;
xcoeff = 1/H;
velcoeff = xcoeff/tcoeff;
filename = 'vs0.01-rho1500';

Lx = 400*xcoeff; Nx = 800; Dx = Lx/Nx;
Ly = 1.5*xcoeff; Ny = 3; Dy = Ly/Ny;
Umax = 0.1*velcoeff;

%Memory
X = (-lap+0.5)*Dx:Dx:Lx+(lap-0.5)*Dx;
Y = (-lap+0.5)*Dy:Dy:Ly+(lap-0.5)*Dy;
T.C = zeros(Nx+2*lap,Ny+2*lap);
hb = zeros(Nx+2*lap,Ny+2*lap);

T.Fx = zeros(Nx+1,Ny);
T.Fy = zeros(Nx,Ny+1);
T.Ux = ones(Nx+1,Ny)*Ux;
T.Uy = ones(Nx,Ny+1)*Uy;

%Time control
dt = 0.25*tcoeff;
t_end = 4000*tcoeff;
Nt = floor((t_end+0.05*dt)/dt);
time = 0;
for i=1:Nt
    
    time = i*dt;
    
    RungeKutta();
    C(:,i) = T.C(lap+1:Nx+lap,lap+2);
    HB(:,i) = hb(lap+1:Nx+lap,lap+2);
    UpdateVelocity();
    
    if (mod(i,100)==0)
        figure(6);
        hold off;
        plot(C(:,i)*H,'ro-','MarkerSize',2);
        hold on;
        plot(HB(:,i)*H,'k-','Linewidth',2);
        %axis  equal;
        axis([0,Nx,0,50]);
        %surf(((C{i}'*20)));view(0,90);
        %shading interp;
        hold on;
        pause(0.01);
    end
    
end
figure(2);
surf(C); shading interp; view(0,90);
figure(3);
contour(C(:,5:5:t_end/dt)',20,'showtext','on');
figure(4);
contour(HB(:,5:5:t_end/dt)',20,'showtext','on');

figure(7);

Hsref = load(['slurryheight-',filename,'.dat']);
Hbref = load(['sandbedheight-',filename,'.dat']);

Nref = 1000;
Hb1D = 0.5*(HB(1:2:Nx-1,Nt/Nref:Nt/Nref:Nt)'+HB(2:2:Nx,Nt/Nref:Nt/Nref:Nt)')*H*xcoeff;
Hs1D = 0.5*(C(1:2:Nx-1,Nt/Nref:Nt/Nref:Nt)'+C(2:2:Nx,Nt/Nref:Nt/Nref:Nt)')*H*xcoeff;
for i=1:2:Nref
    hold off;
    plot(Dx:2*Dx:Nx*Dx,Hb1D(i,:),'k:','Linewidth',2);hold on;
    plot(Dx:2*Dx:Nx*Dx,Hs1D(i,:),'r:','Linewidth',2);   
    %plot(Dx:1*Dx:Nx*Dx,HB(1:1:Nx,i*Nt/Nref)*H*xcoeff,'k:','Linewidth',2);hold on;
    %plot(Dx:1*Dx:Nx*Dx,C(1:1:Nx,i*Nt/Nref)*H*xcoeff,'r:','Linewidth',2);    
    plot(Dx:2*Dx:Nx*Dx,Hbref(i*1,:)*xcoeff,'k-','Linewidth',2);
    plot(Dx:2*Dx:Nx*Dx,Hsref(i*1,:)*xcoeff,'r-','linewidth',2);
    xlabel('\it x^*'),ylabel('\it z^*');
    axis square;
    %axis equal;axis ([0,8,0,1]);
    legend('1D-\ith_b','1D-\ith_s','2D-\ith_b','2D-\ith_s','location','northeast');
    set(gca,'fontname','Times New Roman','fontsize',16);
    
    str1 = ['.\post-output\',num2str(i),'.png'];
    f = getframe(gcf);
    imwrite(f.cdata,str1);
    pause(0.01);
end

sum(sum(abs(Hb1D-Hbref(1:Nref,:)*xcoeff)))/sum(sum(Hbref(1:Nref,:)*xcoeff))
sum(sum(abs(Hs1D-Hsref(1:Nref,:)*xcoeff)))/sum(sum(Hsref(1:Nref,:)*xcoeff))

DATA.Dt = Nt/Nref*dt;
DATA.Dx = Dx*2;
DATA.Hb2D = Hbref;
DATA.Hs2D = Hsref;
DATA.Hb1D = Hb1D;
DATA.Hs1D = Hs1D;
save(['.\data\',filename,'-GcT.mat'],'DATA');

figure (8);
t = t_end/length(Hs1D(:,1)):t_end/length(Hs1D(:,1)):t_end;
x = Lx/length(Hs1D(1,:)):Lx/length(Hs1D(1,:)):Lx;

[tt, xx] = meshgrid(t,x);

ll = 0.1:0.1:1;
[Co,h] = contour(xx,tt,Hsref(1:Nref,:)'*xcoeff,'-','linewidth',2,'showtext','on','Levellist',ll);%
%set(h,'labelspacing',10000);
clabel(Co,h,'FontSize',14,'FontName','Times new roman');
hold on;
contour(xx,tt,Hs1D'*xcoeff,':','linewidth',2);%,'Levellist',ll
set(gca,'Fontname','Times new roman','fontsize',16);
xlabel('\it x^*'),ylabel('\it t^*');

legend('2D-\ith_s','1D-\ith_s','location','Southeast');

figure (9);
ll = 0.05:0.05:0.5;
[Co,h] = contour(xx,tt,Hbref(1:Nref,:)'*xcoeff,'-','linewidth',2,'showtext','on','Levellist',ll);%
%set(h,'labelspacing',10000);
clabel(Co,h,'FontSize',14,'FontName','Times new roman');
hold on;
contour(xx,tt,Hb1D'*xcoeff,':','linewidth',2);%,'Levellist',ll
set(gca,'Fontname','Times new roman','fontsize',16);
xlabel('\it x^*'),ylabel('\it t^*');

legend('2D-\ith_b','1D-\ith_b','location','Southeast');

function SetBoundary()
global Nx Ny lap Cin Ux Uy T
%idxj = 1+lap:floor(Ny/2)+lap;
T.C(1:lap,:) = Cin;
T.C(Nx+1:Nx+lap,:) = repmat(T.C(Nx,:),lap,1);%flipud(T.C(Nx-lap+1:Nx,:));
%T.C(:,1:lap) = fliplr(T.C(:,lap+1:lap+lap));
%T.C(:,Ny+lap+1:Ny+lap*2) = fliplr(T.C(:,Ny+1:Ny+lap));
T.C(:,1:lap) = repmat(T.C(:,lap+1),1,lap);
T.C(:,Ny+lap+1:Ny+lap*2) = repmat(T.C(:,Ny+lap),1,lap);

end

function RungeKutta()
global T lap Nx Ny Clim Cin hb dt velcoeff uset
RGcoeff = [1,0,1;3./4,1./4,1./4;1./3,2./3,2./3];
C0 = T.C(lap+1:Nx+lap,lap+1:Ny+lap);
for i=1:3
    UpdateVelocity();
    SetBoundary();
    FluxReconstruction();
    T.C(lap+1:Nx+lap,lap+1:Ny+lap) = ...
        RGcoeff(i,1)*C0+ ...
        RGcoeff(i,2)*T.C(lap+1:Nx+lap,lap+1:Ny+lap)+ ...
        RGcoeff(i,3)*FluxAccum();
    %T.C = min(T.C,Clim);
end

settlingrate = uset*velcoeff;
cset = min(settlingrate*dt,T.C(lap+1:Nx+lap,lap+1:Ny+lap)-hb(lap+1:Nx+lap,lap+1:Ny+lap));
T.C(lap+1:Nx+lap,lap+1:Ny+lap) = T.C(lap+1:Nx+lap,lap+1:Ny+lap)-cset;

hb(lap+1:Nx+lap,lap+1:Ny+lap) = hb(lap+1:Nx+lap,lap+1:Ny+lap)+cset/1.5;
hb = max(0,hb);
for i=1:Ny+2*lap
    hb(1:lap,i) = hb(lap+1,i);
end

T.C = T.C.*(T.C>=hb)+hb.*(T.C<hb);
%T.C(1:4,:) = Cin;%Cin;
%T.C = T.C.*(T.C<Clim)+Clim.*(T.C>Clim);
end



function L = FluxAccum()
global T Nx Ny dt Dx Dy lap hb Cin HarmonicAverage

HarmonicAverage = @(x,y)((x+y)/2);

L = (T.Fx(1:Nx,:)-T.Fx(2:Nx+1,:))*Dy+(T.Fy(:,1:Ny)-T.Fy(:,2:Ny+1))*Dx;
% 
% Ugrad = (T.C(lap+1:Nx+1+lap,lap+1:Ny+lap)-T.C(lap:Nx+lap,lap+1:Ny+lap))/Dx;
% Ugrad(1,:) = 0;
% 
% hsTmp = T.C; hbTmp = hb;
% UgradTmp = zeros(Nx+2*lap,Ny+2*lap);
% UgradTmp(lap+1:Nx+lap,:) = (hsTmp(lap+2:Nx+lap+1,:)-hsTmp(lap:Nx+lap-1,:))/Dx/2;
% 
% coeffTmp = Cin*(hsTmp-hbTmp).*(1-hsTmp)./(1-hbTmp);%.*(0.05+exp(-0.6*abs(UgradTmp)));
% coeff1 = HarmonicAverage(coeffTmp(lap+1:Nx+1+lap,lap+1:Ny+lap),coeffTmp(lap:Nx+lap,lap+1:Ny+lap));
% 
% % hbF = HarmonicAverage(hb(lap+1:Nx+1+lap,lap+1:Ny+lap),hb(lap:Nx+lap,lap+1:Ny+lap));
% % hsF = HarmonicAverage(T.C(lap+1:Nx+1+lap,lap+1:Ny+lap),T.C(lap:Nx+lap,lap+1:Ny+lap));
% % coeff1 = Cin*(hsF-hbF).*(1-hsF)./(1-hbF);
% coeff2 = (exp(-abs(0.6*Ugrad))+0.1);
% coeff = coeff1.*coeff2;
% L = L+(coeff(2:Nx+1,:).*Ugrad(2:Nx+1,:)-coeff(1:Nx,:).*Ugrad(1:Nx,:))*Dx;
%L = L+(coeff2(2:Nx+1,:)+coeff2(1:Nx,:))*0.5.*(coeff1(2:Nx+1,:).*Ugrad(2:Nx+1,:)-coeff1(1:Nx,:).*Ugrad(1:Nx,:))*Dx;

L = L*dt/Dx/Dy;

end

function UpdateVelocity()
global T Ux Uy lap Nx Ny time
T.Ux(:,:) = 0;%Ux%*(sin(4*time/0.5*2*pi)); %;.*(T.C(lap:Nx+lap,lap+1:Ny+lap)+T.C(lap+1:Nx+lap+1,lap+1:Ny+lap));
T.Uy(:,:) = 0;
% T.Ux(:,:) = Ux.*(Clim-T.C)/0.1.*(T.C<Clim).*(T.C>Clim-0.1);
% T.Ux(:,:) = Ux+Ux*(T.C<CLim-0.1);
%T.Ux(:,:) = Ux.*(T.C<0.5);
%T.Uy(:,:) = Uy.*(0.5-T.C)*10.*(T.C<0.5);
%T.Uy(:,:) = Uy.*(T.C<0.5);
end

function FluxReconstruction()
global Nx Ny lap Ux Umax
global Cin Uin Clim time
global T
% Fx = (4*T.C.^2)./(4*T.C.^2+(1-T.C).^2);
% Fx = Fx.*(1+sin(4*time/0.5*2*pi));
Fx = 0.5*(CalculateFlux(T.C)+Umax*T.C);
Fy = (4*T.C.^2)./(4*T.C.^2+(1-T.C).^2);
%Upwinding and Downwinding flux stencils & smooth intensity in x direction
be = lap+1-1:lap+Nx; bey = lap+1:Ny+lap;
STxU1 =  1./3*Fx(be-2,bey)-7./6*Fx(be-1,bey)+11./6*Fx(be-0,bey);
STxU2 = -1./6*Fx(be-1,bey)+5./6*Fx(be-0,bey)+ 1./3*Fx(be+1,bey);
STxU3 =  1./3*Fx(be-0,bey)+5./6*Fx(be+1,bey)- 1./6*Fx(be+2,bey);
ISxU1 = 13./12*(Fx(be-2,bey)-2*Fx(be-1,bey)+Fx(be-0,bey)).^2+1./4*(Fx(be-2,bey)-4*Fx(be-1,bey)+3*Fx(be-0,bey)).^2;
ISxU2 = 13./12*(Fx(be-1,bey)-2*Fx(be-0,bey)+Fx(be+1,bey)).^2+1./4*(Fx(be-1,bey)-Fx(be+1,bey)).^2;
ISxU3 = 13./12*(Fx(be+0,bey)-2*Fx(be+1,bey)+Fx(be+2,bey)).^2+1./4*(Fx(be+0,bey)-4*Fx(be+1,bey)+3*Fx(be+2,bey)).^2;
STxD1 = -1./6*Fx(be-1,bey)+5./6*Fx(be-0,bey)+ 1./3*Fx(be+1,bey);
STxD2 =  1./3*Fx(be-0,bey)+5./6*Fx(be+1,bey)- 1./6*Fx(be+2,bey);
STxD3 = 11./6*Fx(be+1,bey)-7./6*Fx(be+2,bey)+ 1./3*Fx(be+3,bey);
ISxD1 = 13./12*(Fx(be-1,bey)-2*Fx(be+0,bey)+Fx(be+1,bey)).^2+1./4*(Fx(be-1,bey)-4*Fx(be+0,bey)+3*Fx(be+1,bey)).^2;
ISxD2 = 13./12*(Fx(be+0,bey)-2*Fx(be+1,bey)+Fx(be+2,bey)).^2+1./4*(Fx(be+0,bey)-Fx(be+2,bey)).^2;
ISxD3 = 13./12*(Fx(be+1,bey)-2*Fx(be+2,bey)+Fx(be+3,bey)).^2+1./4*(Fx(be+1,bey)-4*Fx(be+2,bey)+3*Fx(be+3,bey)).^2;

% UxUFlag = T.Ux>=0;
% UxDFlag = T.Ux<0;

UxUFlag = 1; UxDFlag = 0;

STx1 = STxU1.*(UxUFlag)+STxD1.*(UxDFlag);
STx2 = STxU2.*(UxUFlag)+STxD2.*(UxDFlag);
STx3 = STxU3.*(UxUFlag)+STxD3.*(UxDFlag);
ISx1 = ISxU1.*(UxUFlag)+ISxD1.*(UxDFlag);
ISx2 = ISxU2.*(UxUFlag)+ISxD2.*(UxDFlag);
ISx3 = ISxU3.*(UxUFlag)+ISxD3.*(UxDFlag);

epsilon = 1e-6; p = 4;
alpha1 = 3./10./(epsilon+ISx1).^p;
alpha2 = 3./5./(epsilon+ISx2).^p;
alpha3 = 1./10./(epsilon+ISx3).^p;
alpha = alpha1+alpha2+alpha3;
omega1 = alpha1./alpha; omega2 = alpha2./alpha; omega3 = alpha3./alpha;

T.Fx = omega1.*STx1+omega2.*STx2+omega3.*STx3;

% Fx = (4*T.C.^2)./(4*T.C.^2+(1-T.C).^2);
% Fx = Fx.*(1+sin(4*time/0.5*2*pi));
Fx = 0.5*(CalculateFlux(T.C)-Umax*T.C);
Fy = (4*T.C.^2)./(4*T.C.^2+(1-T.C).^2);
%Upwinding and Downwinding flux stencils & smooth intensity in x direction
be = lap+1-1:lap+Nx; bey = lap+1:Ny+lap;
STxU1 =  1./3*Fx(be-2,bey)-7./6*Fx(be-1,bey)+11./6*Fx(be-0,bey);
STxU2 = -1./6*Fx(be-1,bey)+5./6*Fx(be-0,bey)+ 1./3*Fx(be+1,bey);
STxU3 =  1./3*Fx(be-0,bey)+5./6*Fx(be+1,bey)- 1./6*Fx(be+2,bey);
ISxU1 = 13./12*(Fx(be-2,bey)-2*Fx(be-1,bey)+Fx(be-0,bey)).^2+1./4*(Fx(be-2,bey)-4*Fx(be-1,bey)+3*Fx(be-0,bey)).^2;
ISxU2 = 13./12*(Fx(be-1,bey)-2*Fx(be-0,bey)+Fx(be+1,bey)).^2+1./4*(Fx(be-1,bey)-Fx(be+1,bey)).^2;
ISxU3 = 13./12*(Fx(be+0,bey)-2*Fx(be+1,bey)+Fx(be+2,bey)).^2+1./4*(Fx(be+0,bey)-4*Fx(be+1,bey)+3*Fx(be+2,bey)).^2;
STxD1 = -1./6*Fx(be-1,bey)+5./6*Fx(be-0,bey)+ 1./3*Fx(be+1,bey);
STxD2 =  1./3*Fx(be-0,bey)+5./6*Fx(be+1,bey)- 1./6*Fx(be+2,bey);
STxD3 = 11./6*Fx(be+1,bey)-7./6*Fx(be+2,bey)+ 1./3*Fx(be+3,bey);
ISxD1 = 13./12*(Fx(be-1,bey)-2*Fx(be+0,bey)+Fx(be+1,bey)).^2+1./4*(Fx(be-1,bey)-4*Fx(be+0,bey)+3*Fx(be+1,bey)).^2;
ISxD2 = 13./12*(Fx(be+0,bey)-2*Fx(be+1,bey)+Fx(be+2,bey)).^2+1./4*(Fx(be+0,bey)-Fx(be+2,bey)).^2;
ISxD3 = 13./12*(Fx(be+1,bey)-2*Fx(be+2,bey)+Fx(be+3,bey)).^2+1./4*(Fx(be+1,bey)-4*Fx(be+2,bey)+3*Fx(be+3,bey)).^2;

% UxUFlag = T.Ux>=0;
% UxDFlag = T.Ux<0;

UxUFlag = 0; UxDFlag = 1;

STx1 = STxU1.*(UxUFlag)+STxD1.*(UxDFlag);
STx2 = STxU2.*(UxUFlag)+STxD2.*(UxDFlag);
STx3 = STxU3.*(UxUFlag)+STxD3.*(UxDFlag);
ISx1 = ISxU1.*(UxUFlag)+ISxD1.*(UxDFlag);
ISx2 = ISxU2.*(UxUFlag)+ISxD2.*(UxDFlag);
ISx3 = ISxU3.*(UxUFlag)+ISxD3.*(UxDFlag);

epsilon = 1e-6; p = 4;
alpha1 = 3./10./(epsilon+ISx1).^p;
alpha2 = 3./5./(epsilon+ISx2).^p;
alpha3 = 1./10./(epsilon+ISx3).^p;
alpha = alpha1+alpha2+alpha3;
omega1 = alpha1./alpha; omega2 = alpha2./alpha; omega3 = alpha3./alpha;

T.Fx = T.Fx + omega1.*STx1+omega2.*STx2+omega3.*STx3;

end

function [Fx] = CalculateFlux(U)
global Nx Ny lap Ux Dx hb
global Cin Uin  time 
global T velcoeff tcoeff

Ugrad = U;
nx = length(U(:,1));
Ugrad(2:nx-1,:) = (U(3:nx,:)-U(1:nx-2,:))/Dx/2;
%Ugrad1(2:nx,:) = (U(2:nx,:)-U(1:nx-1,:))/Dx/2;
%Ugrad = max(Ugrad,-0.8);

%Fx = -1*0.1.*Cin.*(U-hb)./(1-hb);%.*U
%Fx = (0.1+exp(-0.8*abs(Ugrad))).*(Cin*(((U-hb)).*(1-U)./(1-hb)).*Ugrad)-velcoeff*0.1.*Cin.*(U-hb)./(1-hb);%(0.6*(1-1*exp(-t/200))+0.4*(1-1*exp(-t/500)))*
%Fx = Fx + 0.088*U.*Ugrad.*Ugrad + 0.148*U.*U.*Ugrad;
%Fx = Fx + 0.09*Ugrad.*Ugrad;
%Fx = Fx - 4.49*Ugrad.*Ugrad.*hb + 0.04*Ugrad.*Ugrad;% - 0.449*Ubgrad
%Fx = 1.84*2*(((U)).*(1-U)./(1)).*Ugrad-0.1*U;
%Fx = (U-hb).*Ugrad-0.2*U;

%Fx = 1.*max(1,0.05+0.95*exp(-0.6*abs(Ugrad))).*(Cin*(((U-hb)).*(1-U)./(1-hb)).*Ugrad)-velcoeff*0.1.*Cin.*(U-hb)./(1-hb);%(0.6*(1-1*exp(-t/200))+0.4*(1-1*exp(-t/500)))*
tc = 0.9*(1-1*exp(-(time)/2.5));
Fx = tc*(Cin*(((U-hb)).*(1-U)./(1-hb)).*Ugrad)-velcoeff*0.1.*Cin.*(U-hb)./(1-hb);%

Fx(1:lap,:) = -Cin*0.1*velcoeff;
Fx = -Fx;

end


