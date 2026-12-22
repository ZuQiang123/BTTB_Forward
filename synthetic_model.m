function M = synthetic_model(gridSize)
%SYNTHETIC_MODEL Build a deterministic, two-body test model in A/m.
%   M = synthetic_model() returns a 16 x 12 x 6 double array.
%   M = synthetic_model([nx ny nz]) samples the same geometry at a new size.
%   The first two indices are x and y. Depth increases with the third index.
%   The function uses no files or random numbers and does not change the RNG.

if nargin == 0
    gridSize = [16 12 6];
end
validateattributes(gridSize, {'numeric'}, ...
    {'vector','numel',3,'integer','finite','>=',4});
n = double(gridSize(:)');
x = ((1:n(1)) - 0.5) / n(1);
y = ((1:n(2)) - 0.5) / n(2);
z = ((1:n(3)) - 0.5) / n(3);

% Off-center bodies at different depths exercise both reflection directions.
M = zeros(n);
M(x < 0.4, y >= 0.2 & y < 0.5, z < 0.35) = 1.5;
M(x >= 0.55 & x < 0.9, y >= 0.5 & y < 0.85, z >= 0.35 & z < 0.9) = 2.5;
end
