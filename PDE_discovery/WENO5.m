%function [ P, C, UUx, UUy, hs, hb ] = WENO5(rhos, vs)
%WENO5 Summary of this function goes here
%   Detailed explanation goes here
clear all;
close all;
global Lx Nx Dx Ly Ny Dy lap alphaf
global Cin Clim Uin Ux Uy dt t_end
global T Visc Rhos Rhol vs

rhos = 1500;
vs = 0.01;%0.02;%
%Grid
Lx = 400; Nx = 800; Dx = Lx/Nx;
Ly = 50; Ny = 100; Dy = Ly/Ny;
lap = 3;

Visc = 4e-6;
Rhos = rhos; Rhol = 1e3;
ratio = 1;%39.54;%
%Tranport parameters
Cin = 0.2; Uin = 0.1;
Ux = Uin; Uy = -vs;
Clim = 0.5*1;%;
width = 3e-3;
%Memory
X = (-lap+0.5)*Dx:Dx:Lx+(lap-0.5)*Dx;
Y = (-lap+0.5)*Dy:Dy:Ly+(lap-0.5)*Dy;
T.C = zeros(Nx+2*lap,Ny+2*lap);

%Initialize concentration
 %T.C(1:Nx/2+lap,:) = Cin;
% for i=lap+1:lap+Nx
%     for j=lap+1:lap+12
%         if (j-lap)/(12)*Nx<Nx-(i-lap)
%             T.C(i,j) = Clim;
%         end
%     end
% end

T.Fx = zeros(Nx+1,Ny);
T.Fy = zeros(Nx,Ny+1);
T.Ux = ones(Nx+1,Ny)*Ux;
T.Uy = ones(Nx,Ny+1)*Uy;

alphaf = rand(Nx,Ny)*0.5+0.5;
alphaf = ones(Nx,Ny)*0.5+0.5;
%alphaf(1:Nx/2,:) = 1;
%Time control
t_ref = ratio*Visc*Ly/(9.81*Cin*(Rhos-Rhol)/Rhol*width^2/12);
dt = 2;%t_ref/50/1;%0.1;%
Nt = 1000*2;%500;
t_end = dt*Nt;
% dt = 0.2;
% t_end = 100;

for i=1:Nt
%     if(i>2000)
%         Uin = 0;
%         Ux = 0;
%     end
    
    %pre-processing
%     Ctmp = T.C(lap+1:Nx+lap,lap+1:Ny+lap);
%     Cdelta = (Ctmp>Cin).*(Ctmp-Cin);
%     T.C(lap+1:Nx+lap,lap+1:Ny+lap) = Ctmp-Cdelta;

    RungeKutta();
    
%     T.C(lap+1:Nx+lap,lap+1:Ny+lap) = T.C(lap+1:Nx+lap,lap+1:Ny+lap)+Cdelta;
    
    if (mod(i,10)==0)
        T.C = Sharp(T.C,alphaf);
    end
    
    C{i} = T.C(lap+1:Nx+lap,lap+1:Ny+lap);
    [P{i} UUx{i} UUy{i}] = Slurry(C{i},width);
    T.Ux = UUx{i};
    T.Uy = UUy{i}+Uy;
    %     T.Ux = Ux;
    %     T.Uy = Uy;
    
    
    for j=1:Nx
        % Extract sandbed height
        idx = find(fliplr(C{i}(j,:))>Cin,1);
        if (isempty(idx))
            heightSandbed(j,i) = 0;
        else
            heightSandbed(j,i) = (sum(C{i}(j,1:Ny-idx+1))-Cin*(Ny-idx+1))/(Clim-Cin)*Dy;
        end
        
        ctot = sum(C{i}(j,:))*Dx*Dy;
        hslim = ctot/Cin/Dx;
        
        heightSlurry(j,i) = (ctot-heightSandbed(j,i)*Clim*Dy)/Cin/Dx;
        heightSlurry(j,i) = heightSandbed(j,i) + heightSlurry(j,i);
        
        flux(j,i) = sum(T.Fx(j,:))*Dy;
        
        % Extract slurry height
        idx1 = find(C{i}(j,:)<Cin*0.5,1);
        Uc(j,i) = sum(T.Ux(j,idx1+1:Ny)/(Ny-idx1));
        
        idx2 = find(C{i}(j,:)<Cin*1.1,1);
        if idx2>idx1
            idx2 = idx1;
        end
        Us(j,i) = sum(T.Ux(j,idx2:idx1)/(idx1-idx2+1));
        
%         if(isempty(idx))
%             heightSlurry(j,i) = Ly-0.*Dy;%Ly-(Cin-C{i}(j,Ny))/Cin*Dy;%
%         else if (idx == 1)
%                 heightSlurry(j,i) = 0.*Dy;%0+(C{i}(j,1)/Cin)*Dy;%
%             else
%                 heightSlurry(j,i) = Dy*(0.5*Cin-C{i}(j,idx-1))/(C{i}(j,idx)-C{i}(j,idx-1))+(idx-1.5)*Dy;
%             end
%         end
        
        
        % Reduct sandbed height based on mass conservation
%         ctot = sum(C{i}(j,:))*Dx*Dy;
%         hslim = ctot/Cin/Dx;
%         if (heightSlurry(j,i)>hslim)
%             heightSlurry(j,i) = hslim;
%         end
%         heightSandbed(j,i) = (ctot-Cin*heightSlurry(j,i)*Dx)/(Clim-Cin);
        
%         idx = find(C{i}(j,:)<(Clim+Cin)*0.6,1);
%         if(isempty(idx))
%             heightSandbed(j,i) = Ly-0.*Dy;%Ly-(Cin-C{i}(j,Ny))/Cin*Dy;%
%         else if (idx == 1)
%                 heightSandbed(j,i) = 0.*Dy;%0+(C{i}(j,Ny)/Cin)*Dy;%
%             else
%                 heightSandbed(j,i) = Dy*((Clim+Cin)*0.6-C{i}(j,idx-1))/(C{i}(j,idx)-C{i}(j,idx-1))+(idx-1.5)*Dy;
%             end
%         end
        
    end
    
    
    if (mod(i,10)==0)
        figure(1);
        subplot(4,1,1);
        hold off;
        contourf(((C{i}'*20)),5);view(0,90);colorbar;
        shading interp;
        hold on;
        axis equal;
        %pause(0.01);
        subplot(4,1,2);
        hold off;
        contourf(((P{i}')),50);view(0,90);colorbar;
        shading interp;axis equal;
        hold on;
        %pause(0.01);
        subplot(4,1,3); 
        hold off;
        UUUx = 0.5*(UUx{i}(1:Nx,:)+UUx{i}(2:Nx+1,:));
        UUUy = 0.5*(UUy{i}(:,1:Ny))+UUy{i}(:,2:Ny+1);
        contourf(sqrt(UUUx'.^2),50);axis equal;%+UUUy'.^2
        colorbar;
        %quiver((UUUx'),(UUUy'));
        shading interp;
        hold on;
        %pause(0.01);
        subplot(4,1,4);
        quiver((UUUx'),(UUUy'));
        axis equal;axis([1,Nx,1,Ny]);
        i
        disp(sum(heightSlurry(:,i)*Cin+heightSandbed(:,i)*(Clim-Cin))*Dx/(Cin*Ly*0.1))
        disp(sum(sum(C{i}*Dx*Dy))/Cin/0.1/Ly)
        
        figure (2);
        [xx,yy] = meshgrid(X(lap+1:Nx+lap),Y(lap+1:Ny+lap));
        contourf(xx/Ly,yy/Ly,((C{i}')),5);view(0,90);colorbar;
        shading interp;
        hold on;
        axis equal;
        xlabel('X^*'),ylabel('Z^*');
        set(gcf,'position',[0,400,1500,300]);
        set(gca,'FontName','Times new roman','fontsize',16);
        
        %set(gca,'position',[0 0 1 1]);
        str1 = ['.\output\',num2str(i),'.png'];
        f = getframe(gcf);
        imwrite(f.cdata,str1);
    end
end

xstep = 2; tstep = 2;
for i=1:Nx/xstep
    for j=1:Nt/tstep
        hs(i,j) = mean(mean(heightSlurry(xstep*i-xstep+1:xstep*i,tstep*j-tstep+1:tstep*j)));
        hb(i,j) = mean(mean(heightSandbed(xstep*i-xstep+1:xstep*i,tstep*j-tstep+1:tstep*j)));
    end
end

%outstep = 2;
%hs=heightSlurry(1:2:Nx*3/3,outstep:outstep:Nt);%height;%height(:,t_end/dt/2+1:t_end/dt);%
hs = hs';
%fnameslurry = ['./slurryheight-vs',num2str(vs),'-rho',num2str(Rhos+0),'-cin',num2str(Cin),'.dat'];
fnameslurry = ['./slurryheight-vs',num2str(vs),'-rho',num2str(Rhos+0),'.dat'];
save(fnameslurry,'hs','-ascii');
%hb=heightSandbed(1:2:Nx*3/3,outstep:outstep:Nt);%height;%height(:,t_end/dt/2+1:t_end/dt);%
%fnamesandbed = ['./sandbedheight-vs',num2str(vs),'-rho',num2str(Rhos+0),'-cin',num2str(Cin),'.dat'];
fnamesandbed = ['./sandbedheight-vs',num2str(vs),'-rho',num2str(Rhos+0),'.dat'];
hb = hb';
save(fnamesandbed,'hb','-ascii');
figure (4);
surf(hs);shading interp;
view(0,90);

figure (5);
surf(hb);shading interp;
view(0,90);

hxI(1:Nx-1,:) = (heightSlurry(2:Nx,:)-heightSlurry(1:Nx-1,:))/Dx;
hxI(Nx,:) = 0;
figure (6);
hstrue = heightSlurry-heightSandbed;
vels = flux./Cin./(max(hstrue,5e-2*Ly)).*(hstrue>Ly*0.1).*(heightSlurry<Ly*0.9).*(abs(hxI)<50);
%vels = Us.*(hstrue>25*0.04).*(heightSlurry<25*0.96).*(abs(hxI)<1);
surf(vels);shading interp;
%end

figure (7);
velc = Uc.*(hstrue>Ly*0.1).*(heightSlurry<Ly*0.9).*(abs(hxI)<50);
surf(velc);shading interp;

for i=1:Nx/xstep
    for j=1:Nt/tstep
        velsout(i,j) = mean(mean(vels(xstep*i-xstep+1:xstep*i,tstep*j-tstep+1:tstep*j)));
        velcout(i,j) = mean(mean(velc(xstep*i-xstep+1:xstep*i,tstep*j-tstep+1:tstep*j)));
    end
end

velsout = velsout';
fnamevels = ['./vels-vs',num2str(vs),'-rho',num2str(Rhos+0),'.dat'];
save(fnamevels,'velsout','-ascii');
velcout = velcout';
fnamevelc = ['./velc-vs',num2str(vs),'-rho',num2str(Rhos+0),'.dat'];
save(fnamevelc,'velcout','-ascii');

xcoeff = 1/Ly;
tcoeff = (9.81*Cin*(Rhos-Rhol)/Rhol*width^2/12)/Visc/Ly;
velcoeff = xcoeff/tcoeff;

hsxCO = (heightSlurry(2:Nx,:)-heightSlurry(1:Nx-1,:))/Dx;
hsxC = hsxCO.*(abs(hsxCO)<50);
hbxC = (heightSandbed(2:Nx,:)-heightSandbed(1:Nx-1,:))/Dx;
velcC = velc(2:Nx,:)*velcoeff;
velsC = vels(2:Nx,:)*velcoeff;

nts = max(Nt*0,1);
nte = min(Nt*1,Nt-1);
nxs = max(Nx*0,1);
nxe = min(Nx*1,Nx-1);
time = dt:dt:Nt*dt;
pos = Dx:Dx:Nx*Dx;
[tmat,xmat] = meshgrid(time,pos);

hsxVec = reshape(hsxC(nxs+1:nxe,nts+1:nte),(nxe-nxs)*(nte-nts),1);
hbxVec = reshape(hbxC(nxs+1:nxe,nts+1:nte),(nxe-nxs)*(nte-nts),1);
velcVec = reshape(velcC(nxs+1:nxe,nts+1:nte),(nxe-nxs)*(nte-nts),1);
velsVec = reshape(velsC(nxs+1:nxe,nts+1:nte),(nxe-nxs)*(nte-nts),1);
%hbVec = reshape(heightSandbed(nxs+1:nxe,nts+1:nte)./heightSlurry(nxs+1:nxe,nts+1:nte),(nxe-nxs)*(nte-nts),1);
hsVec = reshape(heightSlurry(nxs+1:nxe,nts+1:nte),(nxe-nxs)*(nte-nts),1);
hbVec = reshape(heightSandbed(nxs+1:nxe,nts+1:nte),(nxe-nxs)*(nte-nts),1);
tVec = reshape(tmat(nxs+1:nxe,nts+1:nte),(nxe-nxs)*(nte-nts),1);
xVec = reshape(xmat(nxs+1:nxe,nts+1:nte),(nxe-nxs)*(nte-nts),1);

idx = (abs(hsxVec)>1e-4).*(abs(velcVec)>1e-4).*(abs(1*velcVec-velsVec)>1e-4);
idx = find(idx==1);

rawdata = [(velcVec(idx)*1-velsVec(idx))./(hsxVec(idx)),hsVec(idx)*xcoeff,hbVec(idx)*xcoeff,hsxVec(idx),hbxVec(idx),tVec(idx)*tcoeff,xVec(idx)*xcoeff];
%fnameraw = ['./rawdata-vs',num2str(vs),'-rho',num2str(Rhos+0),'-cin',num2str(Cin),'.dat'];
fnameraw = ['./rawdata-vs',num2str(vs),'-rho',num2str(Rhos+0),'.dat'];
save(fnameraw,'rawdata','-ascii');

figure (8);
hold on;
%scatter((tVec(idx)),(1*velcVec(idx)-velsVec(idx))./(hsxVec(idx))*1,1);
set(gca,'FontName','Times New Roman','Fontsize',12);

%scatter3(hsxVec,velcVec,velsVec,1);
% hold on;
scatter3(rawdata(:,7),rawdata(:,6),rawdata(:,1),1);
% scatter3(hsxVec,velcVec,velcVec,1);
axis square;%axis([-3,0,0,1,0,1.2]);
view(0,0);
xlabel('hs_x')
%ylabel('U_c')
ylabel('\alpha');

hold on;
hxtmp = -40:0.01:0;
plot(hxtmp,exp(0.8*hxtmp)+0.1,'k');

figure (9);
hist(hsxVec(idx),100);

function SetBoundary()
global Nx Ny lap Cin Ux Uy T
%idxj = 1+lap:floor(Ny/2)+lap;
T.C(1:lap,:) = Cin;
T.C(Nx+1:Nx+lap,:) = repmat(T.C(Nx,:),lap,1);%flipud(T.C(Nx-lap+1:Nx,:));
%T.C(:,1:lap) = fliplr(T.C(:,lap+1:lap+lap));
%T.C(:,Ny+lap+1:Ny+lap*2) = fliplr(T.C(:,Ny+1:Ny+lap));
T.C(:,1:lap) = repmat(T.C(:,lap+1),1,lap);
T.C(:,Ny+lap+1:Ny+lap*2) = repmat(T.C(:,Ny+lap),1,lap);

% T.Ux(1:lap,:) = Ux;
% T.Ux(Nx+1:Nx+lap,:) = flipud(T.Ux(Nx-lap+1:Nx,:));
% T.Ux(:,1:lap) = -fliplr(T.Ux(:,lap+1:lap+lap));
% T.Ux(:,Ny+lap+1:Ny+lap*2) = -fliplr(T.Ux(:,Ny+1:Ny+lap));
%
% T.Uy(1:lap,:) = Uy;
% T.Uy(Nx+1:Nx+lap,:) = flipud(T.Uy(Nx-lap+1:Nx,:));
% T.Uy(:,1:lap) = -fliplr(T.Uy(:,lap+1:lap+lap));
% T.Uy(:,Ny+lap+1:Ny+lap*2) = -fliplr(T.Uy(:,Ny+1:Ny+lap));
end

function RungeKutta()
global T lap Nx Ny Clim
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
SetBoundary();
%T.C = T.C.*(T.C>=0);
%T.C = T.C.*(T.C<Clim)+Clim.*(T.C>Clim);

end

function L = FluxAccum()
global T Nx Ny dt Dx Dy alphaf
T.Fx(2:Nx,:) = T.Fx(2:Nx,:).*(alphaf(1:Nx-1,:)+alphaf(2:Nx,:))*0.5;;%
T.Fy(:,2:Ny) = T.Fy(:,2:Ny).*(alphaf(:,1:Ny-1)+alphaf(:,2:Ny))*0.5;;%
L = (T.Fx(1:Nx,:)-T.Fx(2:Nx+1,:))*Dy+(T.Fy(:,1:Ny)-T.Fy(:,2:Ny+1))*Dx;
L = L*dt/Dx/Dy./alphaf;;%
end

function UpdateVelocity()
global T Ux Uy
% T.Ux(:,:) = Ux;
% T.Uy(:,:) = Uy;
% T.Ux(:,:) = Ux.*(Clim-T.C)/0.1.*(T.C<Clim).*(T.C>Clim-0.1);
% T.Ux(:,:) = Ux+Ux*(T.C<CLim-0.1);
%T.Ux(:,:) = Ux.*(T.C<0.5);
%T.Uy(:,:) = Uy.*(0.5-T.C)*10.*(T.C<0.5);
%T.Uy(:,:) = Uy.*(T.C<0.5);
end

function FluxReconstruction()
global Nx Ny lap
global Cin Uin Clim
global T dt vs
Fx = (T.C);
Fy = (T.C);
%Upwinding and Downwinding flux stencils & smooth intensity in x direction
be = lap+1-1:lap+Nx; bey = lap+1:Ny+lap;
STxU1 =  1./3*Fx(be-2,bey)-7./6*Fx(be-1,bey)+11./6*Fx(be-0,bey);
STxU2 = -1./6*Fx(be-1,bey)+5./6*Fx(be-0,bey)+ 1./3*Fx(be+1,bey);
STxU3 =  1./3*Fx(be-0,bey)+5./6*Fx(be+1,bey)- 1./6*Fx(be+2,bey);
ISxU1 = 13./12*(Fx(be-2,bey)-2*Fx(be-1,bey)+Fx(be-0,bey)).^2+1./4*(Fx(be-2,bey)-4*Fx(be-1,bey)+3*Fx(be-0,bey)).^2;
ISxU2 = 13./12*(Fx(be-1,bey)-2*Fx(be-0,bey)+Fx(be+1,bey)).^2+1./4*(Fx(be-1,bey)-Fx(be+1,bey)).^2;
ISxU3 = 13./12*(Fx(be+0,bey)-2*Fx(be+1,bey)+Fx(be+2,bey)).^2+1./4*(3*Fx(be+0,bey)-4*Fx(be+1,bey)+Fx(be+2,bey)).^2;
STxD1 = -1./6*Fx(be-1,bey)+5./6*Fx(be-0,bey)+ 1./3*Fx(be+1,bey);
STxD2 =  1./3*Fx(be-0,bey)+5./6*Fx(be+1,bey)- 1./6*Fx(be+2,bey);
STxD3 = 11./6*Fx(be+1,bey)-7./6*Fx(be+2,bey)+ 1./3*Fx(be+3,bey);
ISxD1 = 13./12*(Fx(be-1,bey)-2*Fx(be+0,bey)+Fx(be+1,bey)).^2+1./4*(Fx(be-1,bey)-4*Fx(be+0,bey)+3*Fx(be+1,bey)).^2;
ISxD2 = 13./12*(Fx(be+0,bey)-2*Fx(be+1,bey)+Fx(be+2,bey)).^2+1./4*(Fx(be+0,bey)-Fx(be+2,bey)).^2;
ISxD3 = 13./12*(Fx(be+1,bey)-2*Fx(be+2,bey)+Fx(be+3,bey)).^2+1./4*(3*Fx(be+1,bey)-4*Fx(be+2,bey)+Fx(be+3,bey)).^2;

UxUFlag = T.Ux>=0;
UxDFlag = T.Ux<0;

STx1 = STxU1.*(UxUFlag)+STxD1.*(UxDFlag);
STx2 = STxU2.*(UxUFlag)+STxD2.*(UxDFlag);
STx3 = STxU3.*(UxUFlag)+STxD3.*(UxDFlag);
ISx1 = ISxU1.*(UxUFlag)+ISxD1.*(UxDFlag);
ISx2 = ISxU2.*(UxUFlag)+ISxD2.*(UxDFlag);
ISx3 = ISxU3.*(UxUFlag)+ISxD3.*(UxDFlag);

epsilon = 1e-6; p = 2;
alpha1 = 3./10./(epsilon+ISx1).^p;
alpha2 = 3./5./(epsilon+ISx2).^p;
alpha3 = 1./10./(epsilon+ISx3).^p;
alpha = alpha1+alpha2+alpha3;
omega1 = alpha1./alpha; omega2 = alpha2./alpha; omega3 = alpha3./alpha;

T.Fx = omega1.*STx1+omega2.*STx2+omega3.*STx3;

%Upwinding and Downwinding flux stencils & smooth intensity in y direction
be = lap+1-1:lap+Ny; bex = lap+1:lap+Nx;
STyU1 =  1./3*Fy(bex,be-2)-7./6*Fy(bex,be-1)+11./6*Fy(bex,be-0);
STyU2 = -1./6*Fy(bex,be-1)+5./6*Fy(bex,be-0)+ 1./3*Fy(bex,be+1);
STyU3 =  1./3*Fy(bex,be-0)+5./6*Fy(bex,be+1)- 1./6*Fy(bex,be+2);
ISyU1 = 13./12*(Fy(bex,be-2)-2*Fy(bex,be-1)+Fy(bex,be-0)).^2+1./4*(Fy(bex,be-2)-4*Fy(bex,be-1)+3*Fy(bex,be-0)).^2;
ISyU2 = 13./12*(Fy(bex,be-1)-2*Fy(bex,be-0)+Fy(bex,be+1)).^2+1./4*(Fy(bex,be-1)-Fy(bex,be+1)).^2;
ISyU3 = 13./12*(Fy(bex,be+0)-2*Fy(bex,be+1)+Fy(bex,be+2)).^2+1./4*(3*Fy(bex,be+0)-4*Fy(bex,be+1)+Fy(bex,be+2)).^2;
STyD1 = -1./6*Fy(bex,be-1)+5./6*Fy(bex,be-0)+ 1./3*Fy(bex,be+1);
STyD2 =  1./3*Fy(bex,be-0)+5./6*Fy(bex,be+1)- 1./6*Fy(bex,be+2);
STyD3 = 11./6*Fy(bex,be+1)-7./6*Fy(bex,be+2)+ 1./3*Fy(bex,be+3);
ISyD1 = 13./12*(Fy(bex,be-1)-2*Fy(bex,be+0)+Fy(bex,be+1)).^2+1./4*(Fy(bex,be-1)-4*Fy(bex,be+0)+3*Fy(bex,be+1)).^2;
ISyD2 = 13./12*(Fy(bex,be+0)-2*Fy(bex,be+1)+Fy(bex,be+2)).^2+1./4*(Fy(bex,be+0)-Fy(bex,be+2)).^2;
ISyD3 = 13./12*(Fy(bex,be+1)-2*Fy(bex,be+2)+Fy(bex,be+3)).^2+1./4*(3*Fy(bex,be+1)-4*Fy(bex,be+2)+Fy(bex,be+3)).^2;

UyUFlag = T.Uy>=0;
UyDFlag = T.Uy<0;

STy1 = STyU1.*(UyUFlag)+STyD1.*(UyDFlag);
STy2 = STyU2.*(UyUFlag)+STyD2.*(UyDFlag);
STy3 = STyU3.*(UyUFlag)+STyD3.*(UyDFlag);
ISy1 = ISyU1.*(UyUFlag)+ISyD1.*(UyDFlag);
ISy2 = ISyU2.*(UyUFlag)+ISyD2.*(UyDFlag);
ISy3 = ISyU3.*(UyUFlag)+ISyD3.*(UyDFlag);

epsilon = 1e-6; p = 2;
alpha1 = 3./10./(epsilon+ISy1).^p;
alpha2 = 3./5./(epsilon+ISy2).^p;
alpha3 = 1./10./(epsilon+ISy3).^p;
alpha = alpha1+alpha2+alpha3;
omega1 = alpha1./alpha; omega2 = alpha2./alpha; omega3 = alpha3./alpha;

T.Fy = omega1.*STy1+omega2.*STy2+omega3.*STy3;

%Upwinding scheme
% bex = lap:lap+Nx; bey = lap+1:lap+Ny;
% T.Fx = (Fx(bex,bey).*UxUFlag+Fx(bex+1,bey).*UxDFlag);
% bex = lap+1:lap+Nx; bey = lap:lap+Ny;
% T.Fy = Fy(bex,bey).*UyUFlag+Fy(bex,bey+1).*UyDFlag;



% %Close packing correction, Downwind scheme
Cgap = Clim-Cin;
bex = lap+1-1:lap+Nx; bey = lap+1:lap+Ny;
CDownX = T.C(bex,bey).*UxDFlag(:,:)+T.C(bex+1,bey).*UxUFlag(:,:);
Fxtmp = T.Fx;
T.Fx = (CDownX<Clim-Cgap).*T.Fx-(CDownX>Clim-Cgap).*(CDownX-Clim).*T.Fx/Cgap;
T.Fx = (CDownX<Clim).*T.Fx;
% Uxup = T.Ux;
% Uxup(1:Nx+1,1:Ny-1) = T.Ux(1:Nx+1,2:Ny);
% Uxtmp = max(T.Ux,Uxup);
% T.Fx = (Uxtmp>0.6).*Fxtmp+(Uxtmp<0.6).*T.Fx;

Cgap = 0.1;
bex = lap+1:lap+Nx; bey = lap+1-1:lap+Ny;
CDownY = T.C(bex,bey).*UyDFlag(:,:)+T.C(bex,bey+1).*UyUFlag(:,:);
T.Fy = (CDownY<Clim-Cgap).*T.Fy-(CDownY>Clim-Cgap).*(CDownY-Clim).*T.Fy/Cgap;
T.Fy = (CDownY<Clim).*T.Fy;

%T.Fx = T.Fx-(T.Fx>Cin*(1+0)).*((T.Fx-Cin*(1+0)));%/(Clim-Cin)*Clim)

%Boundary correction
T.Fy(:,[1,Ny+1]) = 0;
T.Fx(1,:) = Cin;



bex = lap+1-1:lap+Nx; bey = lap+1:lap+Ny;
T.Fx = T.Fx.*(T.Ux);%+(T.C(bex,bey)>Clim-Cgap).*Uxup
T.Fy = T.Fy.*T.Uy;

% Artificial diffusion to acheive concentration limit


end



