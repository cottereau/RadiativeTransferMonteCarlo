function out = testRayleighXu2021()
%TESTRAYLEIGHXU2021  Xu, Margerin & Mikesell (2021) equipartition benchmark, coupled
%   body/Rayleigh engine (RayleighModel): Comparison.test_Xu2021 with its default run and
%   statistical tolerances. Xu et al. (2021), GJI 228, 1213-1236, doi:10.1093/gji/ggab370.
%   Figures of the benchmark (Fig. 2-3): Examples/ValidationXu2021.
%
%   See also COMPARISON.TEST_XU2021, TESTLAMBXU2021.
out = struct('allPass', Comparison.test_Xu2021());
end
