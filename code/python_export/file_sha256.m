function hash = file_sha256(file)
% The SHA-256 of a file, as a hex string.

[failed, out] = system(sprintf('shasum -a 256 "%s"', file));
if failed
    error('file_sha256:failed', 'Could not hash %s: %s', file, out);
end
hash = strtok(out);
end
