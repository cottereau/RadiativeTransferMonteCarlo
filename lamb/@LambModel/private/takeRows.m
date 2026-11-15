function Q = takeRows(P, rows)
%TAKEROWS  Keep / duplicate the given rows of every per-particle field of P.
Q = P;  n0 = P.N;
for f = fieldnames(P).'
    F = P.(f{1});
    if any(strcmp(f{1}, {'N', 'N0', 'edgeLog', 'capLog', 'emLog'})) || size(F, 1) ~= n0, continue, end
    Q.(f{1}) = F(rows, :);
end
Q.N = numel(rows);
end
