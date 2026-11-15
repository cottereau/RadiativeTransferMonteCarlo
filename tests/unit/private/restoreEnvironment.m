function restoreEnvironment(oldPath, oldRng)
%RESTOREENVIRONMENT  Restore the caller's path and random generator state.
path(oldPath); rng(oldRng);
end
