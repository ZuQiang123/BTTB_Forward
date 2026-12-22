% MEDIUM_MODEL Generate a random medium and plot high-intensity cells.
% Writes M4.mat and myplot4.png. This script uses the current random stream.
clear
clc
tic

%%
% Set up the model grid.
x = 1:256; y=1:256;

Xc = x;  Yc = y;   Zc = 1:64;  % Prism center coordinates.

nx = length(Xc); ny = length(Yc); nz = length(Zc);
[x, y, z] = meshgrid(1:nx, 1:ny, 1:nz);
x = x - nx/2; y = y - ny/2; z = z - nz/2;  % Center the coordinates.
for inn = 1:1

    a_len = 25; b_len = 25; c_len = 15;  % Correlation lengths in grid cells.
    var = 1;  % Perturbation variance before clipping.
    m0  = 1;  % Background magnetization in A/m.
    r   = 0;  % Roughness parameter.
    exponent = 2/(1 + r);  % Exponent of the anisotropic autocorrelation.
    autocorr = exp(-(x.^2./a_len.^2 + y.^2./b_len.^2 + z.^2./c_len.^2).^(exponent/2));
    phi = fftn(autocorr);  % Transform the autocorrelation to the power spectrum.
    phi = fftshift(phi);  % Center the spectrum.
    random_phase = 2*pi * (rand(size(phi)) - 0.5);  % Draw the spectral phases.
    R = sqrt(abs(phi)) .* exp(1i * random_phase);
    r_field = real(ifftn(ifftshift(R)));  % Transform back and retain the real component.
    r_field = r_field - mean(r_field(:));  % Remove the mean before rescaling.
    r_field = r_field / std(r_field(:)) * sqrt(var);
    random_medium = m0 * (1 + r_field);  % Add the perturbation to the background.
    random_medium (random_medium<0) = 0;  % Clip negative magnetization magnitudes to zero.
    Mmax = max(max(max(random_medium)));

end
%%

a = length(Xc); b = length(Yc); c = length(Zc);

vertexIndex=[0 0 0;0 0 1;0 1 0;0 1 1;1 0 0;1 0 1;1 1 0;1 1 1];
cuboidSize=[1,1,1];


map = colormap(jet);

fig = figure;
for k=1:c
    for i = 1:a
        for j =1:b

            if random_medium(i,j,k)>Mmax*0.45

                originPoint=[Xc(i),Yc(j),Zc(k)];
                vertex=originPoint+vertexIndex.*cuboidSize;
                % Connect vertices to form the six prism faces.
                facet=[1 2 4 3;1 2 6 5;1 3 7 5;2 4 8 6;3 4 8 7;5 6 8 7];

                N = floor(random_medium(i,j,k)/Mmax*256);

                patch('Vertices',vertex,'Faces',facet,'FaceColor',map(N,:),'edgecolor','none')
            end

        end
    end
end


view([126,-55]);
grid on
set(gca,'ZDir','reverse');
xticks(0:64:256)
yticks(0:64:256)
zticks(0:16:64)
xticklabels({'0','64','128','192','256'})
yticklabels({[],'64','128','192','256'})
zticklabels({'0',[],'32',[],'64'})
xlabel('Y (km)','FontSize',18)
ylabel('X (km)','FontSize',18)
zlabel('Z (km)','FontSize',18)
axis([0 a,0,b,0,c+32]);
daspect([1 1 1])
colormap(jet)
c=colorbar;
set(c,'YTick',0:0.2:1);  % Tick positions on the normalized color scale.
set(c,'YTickLabel',{'0','1.0','2.0','3.0','4.0','5.0'})  % Display magnetization labels in A/m.
title(c,'Magnetization (A/m)','Fontname', 'Times new roman','FontSize',18,'rotation',90,'position',[62.2,126.7,0])
set(gca,'FontName','Times new roman','Fontsize',18)
title('a=25, b=25, c=15','FontName','Times new roman','FontSize',20, 'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');
exportgraphics(fig, 'myplot4.png', 'Resolution', 300);

M4 = random_medium; save('M4.mat','M4');
