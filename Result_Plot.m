% RESULT_PLOT Export four anomaly maps and four absolute difference maps.
% Requires BtMag1 through BtMag4 and True1 through True4 in matching MAT files.
% Difference plots saturate at 3e-10 nT. Use the arrays for exact maxima.
clear

load('BtMag1.mat')
load('BtMag2.mat')
load('BtMag3.mat')
load('BtMag4.mat')
load('True1.mat')
load('True2.mat')
load('True3.mat')
load('True4.mat')

x = [0:254,256];
y = [0:254,256];

dx  = 1;   dy  = 1;  dz = 1;  % Prism dimensions.
Xc  = x;  Yc = y;   Zc = (2.5:5.5).*dz;  % Prism center coordinates.

xi1 = Xc-dx/2; xi2 = Xc+dx/2;  % Integration limits along x.
yi1 = Yc-dy/2; yi2 = Yc+dy/2;  % Integration limits along y.
zi1 = Zc-dz/2; zi2 = Zc+dz/2;  % Integration limits along z.

a = length(Xc);     b = length(Yc);   c = length(Zc);
l = length(x);     v = length(y);

fig = figure();
imagesc(Xc,Yc,BtMag1)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
clim([-1200 600])
title(cc,'Magnetic Anomaly data (nT)','rotation',90,'Fontname', 'Times New Roman','FontSize',18,'position',[75,118,0])
%cc.Ticks = -200:200:600;
set(gca,'FontName','Times new roman','Fontsize',18)
title('Model I','FontName','Times new roman','Fontsize',20,'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'M1_plot.png', 'Resolution', 300);

%%
fig = figure();
imagesc(Xc,Yc,BtMag2)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
clim([-900 500])
title(cc,'Magnetic Anomaly data (nT)','rotation',90,'Fontname', 'Times New Roman','FontSize',18,'position',[75,118,0])
cc.Ticks = -800:400:500;
set(gca,'FontName','Times new roman','Fontsize',18)
title('Model II','FontName','Times new roman','Fontsize',20,'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'M2_plot.png', 'Resolution', 300);

%%
fig = figure();
imagesc(Xc,Yc,BtMag3)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
clim([-1000 600])
title(cc,'Magnetic Anomaly data (nT)','rotation',90,'Fontname', 'Times New Roman','FontSize',18,'position',[75,118,0])
cc.Ticks = -1000:500:500;
set(gca,'FontName','Times new roman','Fontsize',18)
title('Model III','FontName','Times new roman','Fontsize',20,'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'M3_plot.png', 'Resolution', 300);


%%
fig = figure();
imagesc(Xc,Yc,BtMag4)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
clim([-1000 400])
title(cc,'Magnetic Anomaly data (nT)','rotation',90,'Fontname', 'Times New Roman','FontSize',18,'position',[75,118,0])
cc.Ticks = -800:400:400;
set(gca,'FontName','Times new roman','Fontsize',18)
title('Model IV','FontName','Times new roman','Fontsize',20,'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'M4_plot.png', 'Resolution', 300);


%%
Mis1 = abs(BtMag1-True1);
Mmis1 = max(max(Mis1));
fig = figure();
imagesc(Xc,Yc,Mis1)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
clim([0 0.3*1e-9])
title(cc,'Magnetic Anomaly data (nT)','rotation',90,'Fontname', 'Times New Roman','FontSize',18,'position',[70,118,0])
%cc.Ticks = -800:400:400;
set(gca,'FontName','Times new roman','Fontsize',18)
title('Model I','FontName','Times new roman','Fontsize',20,'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'Mis1_plot.png', 'Resolution', 300);

%%
Mis2 = abs(BtMag2-True2);
Mmis2 = max(max(Mis2));
fig = figure();
imagesc(Xc,Yc,Mis2)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
clim([0 0.3*1e-9])
title(cc,'Magnetic Anomaly data (nT)','rotation',90,'Fontname', 'Times New Roman','FontSize',18,'position',[70,118,0])
%cc.Ticks = -800:400:400;
set(gca,'FontName','Times new roman','Fontsize',18)
title('Model II','FontName','Times new roman','Fontsize',20,'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'Mis2_plot.png', 'Resolution', 300);

%%
Mis3 = abs(BtMag3-True3);
Mmis3 = max(max(Mis3));

fig = figure();
imagesc(Xc,Yc,Mis3)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
clim([0 0.3*1e-9])
title(cc,'Magnetic Anomaly data (nT)','rotation',90,'Fontname', 'Times New Roman','FontSize',18,'position',[70,118,0])
%cc.Ticks = -800:400:400;
set(gca,'FontName','Times new roman','Fontsize',18)
title('Model III','FontName','Times new roman','Fontsize',20,'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'Mis3_plot.png', 'Resolution', 300);

%%
Mis4 = abs(BtMag4-True4);
Mmis4 = max(max(Mis4));
fig = figure();
imagesc(Xc,Yc,Mis4)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
clim([0 0.3*1e-9])
title(cc,'Magnetic Anomaly data (nT)','rotation',90,'Fontname', 'Times New Roman','FontSize',18,'position',[70,118,0])
%cc.Ticks = -800:400:400;
set(gca,'FontName','Times new roman','Fontsize',18)
title('Model IV','FontName','Times new roman','Fontsize',20,'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'Mis4_plot.png', 'Resolution', 300);
