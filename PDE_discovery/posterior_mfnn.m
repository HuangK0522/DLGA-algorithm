%close all;
clear all;
clc;

nrho = 2;
ncase = 4;

rhos = [1200, 1600, 2400;1200, 1600, 2400;1200, 1600, 2400;1200, 1600, 2400];
vs(:,1) = 0.0168*[1, 1.6629, 3.0764, 3.1312];
vs(:,2) = 0.0385*[1, 1.7436, 3.0688, 3.0473];
vs(:,3) = 0.0732*[1, 1.3496, 2.2299, 2.1853];

for i=1:nrho
    for j=1:ncase
        [P, C, UUx, UUy, hs, hb] = WENO5(rhos(j,i),vs(j,i));
        
        Cend{i,j} = C{length(C)};
        hsend{i,j} = hs(length(hs(:,1)),:);
        hbend{i,j} = hb(length(hb(:,1)),:);
    end
end

save ('Cend.mat','Cend')
save ('hsend.mat','hsend')
save ('hbend.mat','hbend')


