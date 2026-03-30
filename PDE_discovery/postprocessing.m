close all;

data = load('Cend.mat');
C = data.Cend;
Hs = data.hsend;
Hb = data.hbend;

nrho = 2;
ncase = 4;

x = 0.5:0.5:125;
y = 0.5:0.5:25;
[xx,yy] = meshgrid(x,y);

for i=1:nrho
    figure(i);
    for j=1:ncase
        subplot(ncase,1,j);
        contourf(xx,yy,((C{i,j}')),5);view(0,90);
        colorbar;caxis([0,0.5]);
        xlabel('x (m)'),ylabel('y (m)');
        axis equal;
        if (j==1)
            title('(a) vertical case');
        else if j==2
                title('(b) low fidelity case');
            else if j==3
                    title('(c) high fidelity case');
                else
                    title('(d) multi fidelity case');
                end
            end
        end
        
        set(gca,'fontname','Times New Roman','fontsize',12);
    end
end

for i=1:nrho
    figure (nrho+i);
    plot(x,Hs{i,1},'k','linewidth',2);hold on;
    plot(x,Hs{i,2},'g','linewidth',2);
    plot(x,Hs{i,3},'b','linewidth',2);
    plot(x,Hs{i,4},'r','linewidth',2);
    plot(x,Hb{i,1},'k--','linewidth',2);
    plot(x,Hb{i,2},'g--','linewidth',2);
    plot(x,Hb{i,3},'b--','linewidth',2);
    plot(x,Hb{i,4},'r--','linewidth',2);
    legend('vertical case, Hs','LF case, Hs', ...
           'HF case, Hs','MF case, Hs',...
           'vertical case, Hb','LF case, Hb', ...
           'HF case, Hb','MF case, Hb');

    axis equal;axis([0,max(x),0,max(y)]);
    xlabel('x (m)'),ylabel('y (m)');
    set(gca,'fontname','Times New Roman','fontsize',20);
end

for i=1:nrho
    for j=1:ncase
        errorHs(i,j) = (sum(abs(Hs{i,3}-Hs{i,j})))/(sum(Hs{i,3}));
        errorHb(i,j) = (sum(abs(Hb{i,3}-Hb{i,j})))/(sum(Hb{i,3}));
    end
end


