% BTTB_FORWARD Compute the anomaly from M1.mat on a 256 x 256 x 64 grid.
% M1 contains magnetization in A/m. BtMag1.mat stores the output in nT.
% This script clears the workspace and overwrites the output file.
clear
clc
tic
load('M1.mat')

Mag_true = M1;

% Set up a regular observation grid and horizontal layers of prisms.
x = 1:256; y=1:256; z = -0.1;
DX = 1;  DY = 1;   DZ = 1;  % Cell dimensions in km.
X = x;    Y = y;   Zg = 0.5:63.5;  % Cell centers, with depth positive downward.

z_min = Zg    -  DZ/2;
z_max = Zg    +  DZ/2;
x_min = x(1)  -  DX/2;
x_max = x(1)  +  DX/2;
y_min = y(1)  -  DY/2;
y_max = y(1)  +  DY/2;

NX = length(X);
NY = length(Y);
NZ = length(Zg);

I_vec = deg2rad(linspace(-10,10,NX)');  % Inclination varies along the first index.
D_vec = deg2rad(linspace(-10,10,NY));  % Declination varies along the second index.
[I, D] = ndgrid(I_vec, D_vec);  % Source directions in radians.

cosI = cos(I); sinI = sin(I);
cosD = cos(D); sinD = sin(D);

k1 = 2 * cosI.^2 .* cosD.^2;
k2 = 2 * cosI.^2 .* sinD.^2;
k3 = 2 * sinI.^2;
k4 = 2 * sinI .* cosI .* sinD;
k5 = 2 * sinI .* cosI .* cosD;
k6 = 2 * cosI.^2 .* sinD .* cosD;

% Double the horizontal dimensions for zero-padded linear convolution.
Nx2 = 2*NX;  Ny2 = 2*NY;

% Store six real geometric kernels for each depth layer.


KernelN1 = (zeros(Nx2, Ny2, NZ));
KernelN2 = (zeros(Nx2, Ny2, NZ));
KernelN3 = (zeros(Nx2, Ny2, NZ));
KernelN4 = (zeros(Nx2, Ny2, NZ));
KernelN5 = (zeros(Nx2, Ny2, NZ));
KernelN6 = (zeros(Nx2, Ny2, NZ));


for k=1:NZ

    for i=1:NX
        for j=1:NY

            Tme = Kernel_Mag(x(i),y(j),z, ...
                x_min(1), y_min(1), z_min(k), ...
                x_max(1), y_max(1), z_max(k));

            KernelN1(i,j,k) = Tme(1);
            KernelN2(i,j,k) = Tme(2);
            KernelN3(i,j,k) = Tme(3);
            KernelN4(i,j,k) = Tme(4);
            KernelN5(i,j,k) = Tme(5);
            KernelN6(i,j,k) = Tme(6);

        end
    end
    % Reflect across y. Kernels 4 and 6 are odd in y.
    for iy = NY+2:Ny2

        KernelN1(:, iy,k) =  KernelN1(:, Ny2 - iy + 2,k);
        KernelN2(:, iy,k) =  KernelN2(:, Ny2 - iy + 2,k);
        KernelN3(:, iy,k) =  KernelN3(:, Ny2 - iy + 2,k);
        KernelN4(:, iy,k) = -KernelN4(:, Ny2 - iy + 2,k);
        KernelN5(:, iy,k) =  KernelN5(:, Ny2 - iy + 2,k);
        KernelN6(:, iy,k) = -KernelN6(:, Ny2 - iy + 2,k);
    end
    % Reflect across x. Kernels 5 and 6 are odd in x.
    for ix = NX+2:Nx2

        KernelN1(ix, :,k) = KernelN1(Nx2 - ix + 2, :,k);
        KernelN2(ix, :,k) = KernelN2(Nx2 - ix + 2, :,k);
        KernelN3(ix, :,k) = KernelN3(Nx2 - ix + 2, :,k);
        KernelN4(ix, :,k) = KernelN4(Nx2 - ix + 2, :,k);
        KernelN5(ix, :,k) = -KernelN5(Nx2 - ix + 2, :,k);
        KernelN6(ix, :,k) = -KernelN6(Nx2 - ix + 2, :,k);
    end

end

% Compute the six FFT convolutions.

Fext1 = zeros(Nx2, Ny2);
Fext2 = zeros(Nx2, Ny2);
Fext3 = zeros(Nx2, Ny2);
Fext4 = zeros(Nx2, Ny2);
Fext5 = zeros(Nx2, Ny2);
Fext6 = zeros(Nx2, Ny2);
Gext_sum1 = zeros(Nx2, Ny2);
Gext_sum2 = zeros(Nx2, Ny2);
Gext_sum3 = zeros(Nx2, Ny2);
Gext_sum4 = zeros(Nx2, Ny2);
Gext_sum5 = zeros(Nx2, Ny2);
Gext_sum6 = zeros(Nx2, Ny2);

for iz = 1:NZ
    % Place the weighted magnetization in the upper-left block.
    KK = Mag_true(:,:,iz);
    Fext1(1:NX, 1:NY) =-k1.*KK;
    Fext2(1:NX, 1:NY) =-k2.*KK;
    Fext3(1:NX, 1:NY) =k3.*KK;
    Fext4(1:NX, 1:NY) =k4.*KK;
    Fext5(1:NX, 1:NY) =k5.*KK;
    Fext6(1:NX, 1:NY) =k6.*KK;

    % Accumulate products over depth in the frequency domain.
    Gext_sum1 = Gext_sum1 + fft2(Fext1) .* fft2(KernelN1(:,:,iz));
    Gext_sum2 = Gext_sum2 + fft2(Fext2) .* fft2(KernelN2(:,:,iz));
    Gext_sum3 = Gext_sum3 + fft2(Fext3) .* fft2(KernelN3(:,:,iz));
    Gext_sum4 = Gext_sum4 + fft2(Fext4) .* fft2(KernelN4(:,:,iz));
    Gext_sum5 = Gext_sum5 + fft2(Fext5) .* fft2(KernelN5(:,:,iz));
    Gext_sum6 = Gext_sum6 + fft2(Fext6) .* fft2(KernelN6(:,:,iz));
end
% clear k1 k2 k3 k4 k5 k6
% clear KernelN1 KernelN2 KernelN3 KernelN4 KernelN5 KernelN6
% clear Mag_true
% clear Fext1 Fext2 Fext3 Fext4 Fext5 Fext6
% Invert each spectrum and extract the original observation grid.
Gext1 = ifft2(Gext_sum1);
Mt1 = real(Gext1(1:NX, 1:NY));

Gext1 = ifft2(Gext_sum2);
Mt2 = real(Gext1(1:NX, 1:NY));

Gext1 = ifft2(Gext_sum3);
Mt3 = real(Gext1(1:NX, 1:NY));

Gext1 = ifft2(Gext_sum4);
Mt4 = real(Gext1(1:NX, 1:NY));

Gext1 = ifft2(Gext_sum5);
Mt5 = real(Gext1(1:NX, 1:NY));

Gext1 = ifft2(Gext_sum6);
Mt6 = real(Gext1(1:NX, 1:NY));

% clear Gext_sum1 Gext_sum2 Gext_sum3 Gext_sum4 Gext_sum5 Gext_sum6
% clear Gext1

BtMag1 =Mt1+Mt2+Mt3+Mt4+Mt5+Mt6;
toc

figure()
imagesc(BtMag1)
colormap("jet")
colorbar

save('BtMag1.mat','BtMag1')
