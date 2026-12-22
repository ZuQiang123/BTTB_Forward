function [fast, direct, maxAbs] = run_demo(M, Q)
%RUN_DEMO Compare FFT convolution and direct summation on the same volume.
%   [fast,direct,maxAbs] = run_demo() uses the bundled two-body example.
%   run_demo(M,Q) accepts a small 3-D array of induced magnitudes (A/m)
%   and an optional nonnegative remanent-to-induced magnitude ratio Q.
%   All outputs are in nT. No workspace, file or figure is cleared or saved.
%
%   This compact implementation uses the original prism functions. It
%   constructs one layer at a time and sums spectra before the inverse FFT.

if nargin < 1
    M = synthetic_model();
end
if nargin < 2
    Q = 0;
end
validateattributes(M, {'double'}, {'real','finite','nonnegative','nonempty','ndims',3});
validateattributes(Q, {'double'}, {'scalar','finite','real','nonnegative'});
[nx, ny, nz] = size(M);
assert(nx >= 2 && ny >= 2, 'Provide at least two cells per horizontal axis.');
assert(nx*ny*numel(M) <= 5e7, ...
    'Use a smaller grid for direct summation. See the large-grid tutorial.');

% Unit cells in km with receivers 0.1 km above the top face.
[X,Y] = ndgrid(1:nx,1:ny);
[I,D] = ndgrid(deg2rad(linspace(-10,10,nx)),deg2rad(linspace(-10,10,ny)));
a = cos(I).*cos(D);
b = cos(I).*sin(D);
c = sin(I);

% Add remanence at inclination 45 degrees and declination 0 degrees.
% Both calculations use the same source-local projection direction (I,D).
u = a + Q*cosd(45);
v = b;
w = c + Q*sind(45);
scale = hypot(hypot(u,v),w);
Im = atan2(w,hypot(u,v));
Dm = atan2(v,u);
weights = cat(3,-2*u.*a,-2*v.*b,2*w.*c,w.*b+v.*c,w.*a+u.*c,v.*a+u.*b);

% A zero row and column separate the original and reflected offsets.
sx = reshape([1 1 1 1 -1 -1],1,1,6);
sy = reshape([1 1 1 -1 1 -1],1,1,6);
spectrum = complex(zeros(2*nx,2*ny));
direct = zeros(nx,ny);
for k = 1:nz
    G = zeros(2*nx,2*ny,6);
    for i = 1:nx
        for j = 1:ny
            G(i,j,:) = Kernel_Mag(i,j,-0.1,0.5,0.5,k-1,1.5,1.5,k);
            % Every nonzero source contributes at every observation point.
            if M(i,j,k) > 0
                response = prism_m(X(:),Y(:),-0.1,i-0.5,i+0.5,j-0.5,j+0.5, ...
                    k-1,k,Im(i,j),Dm(i,j),I(i,j),D(i,j));
                direct = direct + M(i,j,k)*scale(i,j)*reshape(response,nx,ny);
            end
        end
    end
    G(1:nx,ny+2:end,:) = G(1:nx,ny:-1:2,:).*sy;
    G(nx+2:end,:,:) = G(nx:-1:2,:,:).*sx;
    for h = 1:6
        F = fft2(M(:,:,k).*weights(:,:,h),2*nx,2*ny);
        spectrum = spectrum + F.*fft2(G(:,:,h));
    end
end
field = real(ifft2(spectrum));
fast = field(1:nx,1:ny);
maxAbs = max(abs(fast(:)-direct(:)));
tol = 1e-8 + 1e-10 * max(abs(direct(:)));
assert(all(isfinite(fast(:))) && all(isfinite(direct(:))) && maxAbs <= tol, ...
    'FFT and direct predictions disagree. Max difference: %.6g nT.',maxAbs);
fprintf('PASS: %d x %d x %d, Q = %g, maximum absolute difference = %.6g nT\n', ...
    nx,ny,nz,Q,maxAbs);
end
