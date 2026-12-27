function hash = mv_hash(value, isFile)
%MV_HASH SHA256 for reproducible protocol/source/input provenance.
if nargin < 2, isFile = false; end
engine = java.security.MessageDigest.getInstance('SHA-256');
if isFile
    file = fopen(value,'rb');
    if file < 0, error('mv:HashFile','Cannot read %s.',value); end
    closer = onCleanup(@() fclose(file)); %#ok<NASGU>
    while ~feof(file)
        engine.update(fread(file,1024*1024,'*uint8'));
    end
else
    engine.update(unicode2native(char(value),'UTF-8'));
end
hash = lower(reshape(dec2hex(typecast(engine.digest(),'uint8'),2)',1,[]));
end
