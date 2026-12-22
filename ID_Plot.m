% ID_PLOT Export the inclination and declination maps in degrees.
% The two PNG files are written in the current directory.
%% Direction maps for the standard grid
I = (linspace(-10,10,256));
D = (linspace(-10,10,256));

Ih = zeros(256,256);
Dh = zeros(256,256);

for i=1:256
    for j=1:256
        Ih(i,j) = I(i);
        Dh(i,j) = D(j);
    end
end
Xc = [0:254,256];
Yc = [0:254,256];
fig = figure();
imagesc(Xc,Yc,Ih)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
title(cc,'Inclination (^o)','Fontname', 'Times new roman','Fontsize',18,'rotation',90,'Position',[65,117,0])
set(gca,'FontName','Times new roman','Fontsize',18)
title('Inclination','FontName','Times new roman','Fontsize',20,'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'I_plot.png', 'Resolution', 300);

fig = figure();
imagesc(Xc,Yc,Dh)
set(gca,'YDir','normal');
xlabel('X (km)')
ylabel('Y (km)')
xticks(0:64:256)
yticks(64:64:256)
daspect([1 1 1])
colormap(jet)
cc=colorbar;
title(cc,'Declination (^o)','Fontname', 'Times new roman','Fontsize',18,'rotation',90,'Position',[65,117,0])
title('Declination','FontName','Times new roman','Fontsize',20, 'FontWeight', 'bold')
set(gca,'FontName','Times new roman','Fontsize',18, 'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'D_plot.png', 'Resolution', 300);
