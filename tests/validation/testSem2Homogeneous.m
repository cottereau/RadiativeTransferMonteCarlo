function out = testSem2Homogeneous()
%TESTSEM2HOMOGENEOUS  sem2_assemble / sem2_solve_pml with two identical materials must
%   reproduce SEMWavePropagation's sem_assemble / sem_solve_pml (small PML half-space run).
here = fileparts(mfilename('fullpath'));
sem = fullfile(here, '..', '..', '..', '..', 'SEMWavePropagation', 'src');
out = struct('pass', false, 'expectedFailure', 'SEMWavePropagation repository not found next to MCRTE');
if ~isfolder(sem), return; end
addpath(sem);
mat = struct('E', 70e9, 'nu', 0.33, 'rho', 2700);
pb = [0 0.08; 0 0.06];  th = [0.02 0.02; 0 0.02];
mesh = sem_mesh([pb(:,1) - th(:,1), pb(:,2) + th(:,2)], [17 11], 2);
ref = sem_assemble(mesh, mat, 'PSV');
elemMat = 1 + (mean(reshape(mesh.nodes(mesh.conn.', 2), [], size(mesh.conn, 1)), 1).' > 0.03);
new = sem2_assemble(mesh, [mat mat], elemMat);
eK = norm(new.K - ref.K, 'fro')/norm(ref.K, 'fro');
eM = norm(diag(new.M) - diag(ref.M))/norm(diag(ref.M));
fprintf('K rel diff %.2e, M rel diff %.2e, dtCritical %.6g vs %.6g\n', eK, eM, new.dtCritical, ref.dtCritical);
assert(eK < 1e-12 && eM < 1e-12, 'sem2_assemble differs from sem_assemble');

pml = sem_pml_profile(ref, pb, th);
src = struct('position', [0.04 0.01], 'direction', 2, 'waveform', sem_hann_sine(1.5e5, 3, 1));
o = struct('dt', 0.5*ref.dtCritical);
r1 = sem_solve_pml(ref, pml, src, 2e-5, o);
r2 = sem2_solve_pml(new, sem_pml_profile(new, pb, th), src, 2e-5, o);
eU = norm(r2.U - r1.U, 'fro')/norm(r1.U, 'fro');
fprintf('U rel diff %.2e\n', eU);
assert(eU < 1e-6, 'sem2_solve_pml differs from sem_solve_pml');      % sem2 stores snapshots in single
fprintf('testSem2Homogeneous: PASS\n');
out = struct('pass', true);
end
