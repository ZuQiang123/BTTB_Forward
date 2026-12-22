function test_synthetic()
%TEST_SYNTHETIC Check the fixture, reference range and four small test cases.
%   Run from a fresh checkout using test_synthetic in the MATLAB console.
here = fileparts(mfilename('fullpath'));
s = load(fullfile(here,'synthetic_demo.mat'),'M');
assert(isequal(s.M,synthetic_model()),'The fixture and generator disagree.');

[fast,direct] = run_demo(s.M);
assert(isequal(size(fast),[16 12]) && isequal(size(direct),[16 12]));
assert(abs(min(fast(:)) + 390.781858266253) < 1e-7);
assert(abs(max(fast(:)) - 334.930845949302) < 1e-7);
remanent = run_demo(s.M,0.5);
assert(norm(remanent-fast,'fro') > 1);
run_demo(synthetic_model([11 9 5]),0.3);
[zeroFast,zeroDirect] = run_demo(zeros(4,5,3));
assert(~any(zeroFast(:)) && ~any(zeroDirect(:)));
fprintf('All synthetic checks passed.\n');
end
