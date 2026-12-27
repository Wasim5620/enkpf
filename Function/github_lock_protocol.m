function github_lock_protocol(directory, protocol)
%GITHUB_LOCK_PROTOCOL Refuse source/input/protocol changes inside a rerun.
if ~isfolder(directory), mkdir(directory); end
target = fullfile(directory,'Protocol.json');
serialized = jsonencode(protocol,PrettyPrint=true);
if isfile(target)
    assert(isequaln(jsondecode(fileread(target)),jsondecode(serialized)), ...
        'github:ProtocolChanged','A rerun protocol is already locked here. Use a new output version.');
else
    stream = fopen(target,'w'); assert(stream>=0,'github:Write','Cannot write %s.',target);
    cleanup = onCleanup(@()fclose(stream)); %#ok<NASGU>
    fwrite(stream,serialized,'char');
end
end
