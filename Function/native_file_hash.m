function value = native_file_hash(path)
%NATIVE_FILE_HASH Portable SHA-256 of file bytes, without shell interpolation.
fid = fopen(path,'rb');
if fid < 0, error('native:Read','Cannot read %s.',path); end
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
bytes = fread(fid,Inf,'*uint8');
engine = java.security.MessageDigest.getInstance('SHA-256');
engine.update(bytes);
value = lower(reshape(dec2hex(typecast(engine.digest(),'uint8'),2)',1,[]));
end
