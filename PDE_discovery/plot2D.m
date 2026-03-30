close all;
clear all;

filename{1} = ['rawdata-vs0.01-rho1200.dat'];
filename{2} = ['rawdata-vs0.01-rho1500.dat'];
filename{3} = ['rawdata-vs0.01-rho2000.dat'];
filename{4} = ['rawdata-vs0.02-rho1500.dat'];
filename{5} = ['rawdata-vs0.01-rho1500-cin0.1.dat'];
filename{6} = ['rawdata-vs0.005-rho1500.dat'];
filename{7} = ['rawdata-vs0.01-rho1100.dat'];


tcoeff = [5,2,1,2,2,2,10];
for j=1:7
    
    A = load (filename{j});
    
    t = A(:,6);
    alpha = A(:,1);
    hsx = A(:,4);
    
    [tsort,tidx] = sort(t);
    
    dt = 0.1;
    Nt = floor(max(t)/dt)+1;
    tstart = 0;
    tend = Nt*dt;
    
    startIdx = ones(Nt+1,1);
    for i=2:Nt+1
        idx = find((tsort>tstart+(i-1)*dt),1);
        if isempty(idx)
            startIdx(i) = length(A);
        else
            startIdx(i) = find((tsort>tstart+(i-1)*dt),1);
        end
    end
    
    alphamean = zeros(Nt,1);
    alphastd = zeros(Nt,1);
    for i=1:Nt
        alphamean(i) = mean(alpha(startIdx(i):startIdx(i+1)-1));
        alphastd(i) = std(alpha(startIdx(i):startIdx(i+1)-1));
    end
    
    figure(1); dt = dt*tcoeff(j);
    plot(dt:dt:Nt*dt,alphamean,'b','linewidth',2);
    hold on;
    plot(dt:dt:Nt*dt,alphamean+alphastd,'r:','linewidth',2);
    plot(dt:dt:Nt*dt,alphamean-alphastd,'g:','linewidth',2);
    
    time = dt:dt:Nt*dt;
    plot(time,0.9*(1-exp(-time/2.5)),'k','linewidth',2);
    
    set(gca,'FontName','Times new roman','fontsize',16);
    xlabel('\itt^*'),ylabel('\itGc');
    
    le = legend('$\bar Gc$','$\bar Gc+\sigma_{Gc}$','$\bar Gc-\sigma_{Gc}$','$0.9(1-exp(-0.4t^*))$','location','SouthEast');
    set(le,'Interpreter','latex');
    
end

for j=1:7
    
    A = load (filename{j});
    
    alpha = A(:,1);
    hsx = A(:,4);
    
    [tsort,tidx] = sort(hsx);
    
    dt = 0.02;
    tstart = max(hsx)-10;
    Nt = floor((max(hsx)-tstart)/dt)+1;
    
    tend = Nt*dt;
    
    startIdx = ones(Nt+1,1);
    for i=2:Nt+1
        idx = find((tsort>tstart+(i-1)*dt),1);
        if isempty(idx)
            startIdx(i) = length(A);
        else
            startIdx(i) = find((tsort>tstart+(i-1)*dt),1);
        end
    end
    
    alphamean = zeros(Nt,1);
    alphastd = zeros(Nt,1);
    alphanew = alpha(tidx);
    for i=1:Nt
        alphamean(i) = mean(alphanew(startIdx(i):startIdx(i+1)));
        alphastd(i) = std(alphanew(startIdx(i):startIdx(i+1)));
    end
    
    figure(2);
    plot(tstart+dt:dt:tstart+(Nt-5)*dt,alphamean(1:Nt-5),'b','linewidth',2);
    hold on;
    plot(tstart+dt:dt:tstart+(Nt-5)*dt,alphamean(1:Nt-5)+alphastd(1:Nt-5),'r:','linewidth',2);
    plot(tstart+dt:dt:tstart+(Nt-5)*dt,alphamean(1:Nt-5)-alphastd(1:Nt-5),'g:','linewidth',2);
    
    t = tstart+dt:dt:tstart+Nt*dt;
    nt = length(t);
    
    hsdx = (max(hsx)-10):0.1:max(hsx);
    alphafit = 0.05+0.95*exp(-abs(hsdx)*0.6);
    nhsx = length(hsdx);
    plot(hsdx(nhsx-floor(0.9*nhsx):nhsx),alphafit(nhsx-floor(0.9*nhsx):nhsx),'k','linewidth',2);
    
    ratio = 0.8;
    
    yfit = (alphamean(nt-floor(ratio*nt):(nt-5))-0.05)/0.95;
    xfit = abs(t(nt-floor(ratio*nt):(nt-5)));
    coeff = sum((xfit)*log(yfit))/sum(xfit.^2)
    
    set(gca,'FontName','Times new roman','fontsize',16);
    xlabel('\it\partial h_s^*/\partial x^*'),ylabel('\itGc');
    
    le = legend('$\bar Gc$','$\bar Gc+\sigma_{Gc}$','$\bar Gc-\sigma_{Gc}$','$0.05+0.95exp(-0.6\partial h_s^*/\partial x^*)$','location','NorthWest');
    set(le,'Interpreter','latex');
    hold on;
end

