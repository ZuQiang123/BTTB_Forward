clear
clc
tic

%%
% 建立正演矩阵
x = 1:256; y=1:256;

Xc = x;  Yc = y;   Zc = 1:64;%立方体中心坐标

nx = length(Xc); ny = length(Yc); nz = length(Zc);
[x, y, z] = meshgrid(1:nx, 1:ny, 1:nz);
x = x - nx/2; y = y - ny/2; z = z - nz/2;  % 中心化坐标
for inn = 1:1

    a_len = 25; b_len = 25; c_len = 15; % 自相关长度
    var = 1;               % 方差
    m0  = 1;               % 背景磁化强度 A/m
    r   = 0;               % 粗糙因子
    exponent = 2/(1 + r);  % % 计算混合型椭圆自相关函数-混合指数
    autocorr = exp(-(x.^2./a_len.^2 + y.^2./b_len.^2 + z.^2./c_len.^2).^(exponent/2));
    phi = fftn(autocorr); % 傅里叶变换得到功率谱
    phi = fftshift(phi);  % 中心化
    random_phase = 2*pi * (rand(size(phi)) - 0.5);% 生成随机相位场
    R = sqrt(abs(phi)) .* exp(1i * random_phase);
    r_field = real(ifftn(ifftshift(R)));          % 逆傅里叶变换得到随机扰动
    r_field = r_field - mean(r_field(:));         % 标准化随机场
    r_field = r_field / std(r_field(:)) * sqrt(var);
    random_medium = m0 * (1 + r_field);           % 生成随机介质模型
    random_medium (random_medium<0) = 0;          % 去除非零值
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
                % 定义6个平面分别对应的顶点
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
set(c,'YTick',0:0.2:1); %色标值范围及显示间隔
set(c,'YTickLabel',{'0','1.0','2.0','3.0','4.0','5.0'}) %具体刻度赋值
title(c,'Magnetization (A/m)','Fontname', 'Times new roman','FontSize',18,'rotation',90,'position',[62.2,126.7,0])
set(gca,'FontName','Times new roman','Fontsize',18)
title('a=25, b=25, c=15','FontName','Times new roman','FontSize',20, 'FontWeight', 'bold')
set(gca, 'FontWeight', 'bold');  
exportgraphics(fig, 'myplot4.png', 'Resolution', 300);

M4 = random_medium; save('M4.mat','M4');