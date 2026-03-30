close all;
clear all;

filename{4} = ['.\data\vs0.01-rho1500.mat'];
filename{3} = ['.\data\vs0.01-rho1500-GcT.mat'];
filename{2} = ['.\data\vs0.01-rho1500-Gc1.mat'];
filename{1} = ['.\data\vs0.01-rho1500-Gc0.mat'];


caseTitleH{1} = ['(a) '];
caseTitleH{2} = ['(b) '];
caseTitleH{3} = ['(c) '];
caseTitleH{4} = ['(d) '];
caseTitleH{5} = ['(e) '];
caseTitleH{6} = ['(f) '];
caseTitleH{7} = ['(g) '];
caseTitleH{8} = ['(h) '];
caseTitleT{1} = ['case \itGc\rm = 0'];
caseTitleT{2} = ['case \itGc\rm = 1'];
caseTitleT{3} = ['case \itGc\rm(\itt^*\rm)'];
caseTitleT{4} = ['case \itGc\rm(\itt^*\rm, \itx^*\rm)'];


for j=1:4
    A = load (filename{j});
    data = A.DATA;
    dx = data.Dx;
    dt = data.Dt;
    hs1D = data.Hs1D;
    hb1D = data.Hb1D;
    hs2D = data.Hs2D/50;
    hb2D = data.Hb2D/50;
    nt = length(hs1D(:,1));
    nx = length(hs1D(1,:));
    
    t = dt:dt:nt*dt;
    x = dx:dx:nx*dx;
    [tt,xx] = meshgrid(t,x);
    
    figure(1);
    subplot(2,2,j);
    plot(x,hs1D(nt/10,:),'k','linewidth',2);hold on;
    plot(x,hs1D(nt/5*1,:),'r','linewidth',2);
    plot(x,hs1D(nt/5*2,:),'g','linewidth',2);
    plot(x,hs1D(nt/5*3,:),'b','linewidth',2);
    plot(x,hs1D(nt/5*5,:),'m','linewidth',2);
    plot(x,hs2D(nt/10,:),'k:','linewidth',2);hold on;
    plot(x,hs2D(nt/5*1,:),'r:','linewidth',2);
    plot(x,hs2D(nt/5*2,:),'g:','linewidth',2);
    plot(x,hs2D(nt/5*3,:),'b:','linewidth',2);
    plot(x,hs2D(nt/5*5,:),'m:','linewidth',2);
    
    tleg{1} = ['\itt^*=\rm',num2str(nt*dt/10,'%.2f')];
    tleg{2} = ['\itt^*=\rm',num2str(nt*dt/5,'%.2f')];
    tleg{3} = ['\itt^*=\rm',num2str(nt*dt/5*2,'%.2f')];
    tleg{4} = ['\itt^*=\rm',num2str(nt*dt/5*3,'%.2f')];
    tleg{5} = ['\itt^*=\rm',num2str(nt*dt/5*5,'%.2f')];
    if j==1
        legend(tleg{1},tleg{2},tleg{3},tleg{4},tleg{5});
    end
    xlabel('\it x^*'),ylabel('\it z^*');
    title([caseTitleH{j},'\it h_s^* \rmof ', caseTitleT{j}]);
    
    set(gca,'fontname','Times New Roman','fontsize',14);
    
    figure (2);
    subplot(2,2,j);
    plot(x,hb1D(nt/10,:),'k','linewidth',2);hold on;
    plot(x,hb1D(nt/5*1,:),'r','linewidth',2);
    plot(x,hb1D(nt/5*2,:),'g','linewidth',2);
    plot(x,hb1D(nt/5*3,:),'b','linewidth',2);
    plot(x,hb1D(nt/5*5,:),'m','linewidth',2);
    plot(x,hb2D(nt/10,:),'k:','linewidth',2);hold on;
    plot(x,hb2D(nt/5*1,:),'r:','linewidth',2);
    plot(x,hb2D(nt/5*2,:),'g:','linewidth',2);
    plot(x,hb2D(nt/5*3,:),'b:','linewidth',2);
    plot(x,hb2D(nt/5*5,:),'m:','linewidth',2);
    
    tleg{1} = ['\itt^*=\rm',num2str(nt*dt/10,'%.2f')];
    tleg{2} = ['\itt^*=\rm',num2str(nt*dt/5,'%.2f')];
    tleg{3} = ['\itt^*=\rm',num2str(nt*dt/5*2,'%.2f')];
    tleg{4} = ['\itt^*=\rm',num2str(nt*dt/5*3,'%.2f')];
    tleg{5} = ['\itt^*=\rm',num2str(nt*dt/5*5,'%.2f')];
    if j==1
        legend(tleg{1},tleg{2},tleg{3},tleg{4},tleg{5});
    end
    xlabel('\it x^*'),ylabel('\it z^*');
    title([caseTitleH{j},'\it h_b^* \rmof ', caseTitleT{j}]);
    
    set(gca,'fontname','Times New Roman','fontsize',14);
    
    figure (3);
    subplot(4,2,2*j-1);
    ll = 0.1:0.1:1;
    [Co,h] = contour(xx,tt,hs2D(1:nt,1:nx)',':','linewidth',2,'showtext','on','Levellist',ll);
    clabel(Co,h,'FontSize',14,'FontName','Times new roman');
    hold on;
    contour(xx,tt,hs1D(1:nt,1:nx)','-','linewidth',2,'Levellist',ll);%
    set(gca,'Fontname','Times new roman','fontsize',16);
    xlabel('\it x^*'),ylabel('\it t^*');
    title([caseTitleH{2*j-1},'\it h_s^* \rmof ',caseTitleT{j}]);    
    if j==1
        legend('2D-\ith_s^*','1D-\ith_s^*','location','Southeast');
    end
    
    figure (3);
    subplot(4,2,2*j);
    ll = 0.05:0.05:0.5;
    [Co,h] = contour(xx,tt,hb2D(1:nt,1:nx)',':','linewidth',2,'showtext','on','Levellist',ll);%
    %set(h,'labelspacing',10000);
    clabel(Co,h,'FontSize',14,'FontName','Times new roman');
    hold on;
    contour(xx,tt,hb1D(1:nt,1:nx)','-','linewidth',2,'Levellist',ll);%
    set(gca,'Fontname','Times new roman','fontsize',16);
    xlabel('\it x^*'),ylabel('\it t^*');
    title([caseTitleH{2*j},'\it h_b^* \rmof ',caseTitleT{j}]);
    if j==1
        legend('2D-\ith_b^*','1D-\ith_b^*','location','Southeast');
    end
end