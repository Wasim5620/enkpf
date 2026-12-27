function native_finalize_exports(resultsRoot)
%NATIVE_FINALIZE_EXPORTS Bind CSV rows to saved numerical checkpoint hashes.
% Re-export stored tables only; does not execute a model or alter any score.
modes={'script_reproduction','peak_stability','fixed_origins'};
for mode=modes
    folder=fullfile(resultsRoot,mode{1});
    path=fullfile(folder,'Run_Manifest.csv');
    if ~isfile(path), continue; end
    manifest=readtable(path,'TextType','string');
    manifest.Reason=string(manifest.Reason);
    manifest.Reason(ismissing(manifest.Reason) | manifest.Reason=="NaN")="";
    noticePath=fullfile(folder,'Execution_Notice.json');
    if isfile(noticePath)
        notice=jsondecode(fileread(noticePath));
        if notice.Interrupted
            manifest.Reason(manifest.Status=="not_run")=string(notice.Reason);
            writetable(manifest,path);
            writetable(manifest,fullfile(folder,'Native_Forecast_Results.xlsx'), ...
                'Sheet','Run_Manifest','WriteMode','overwritesheet');
        end
    end
    rows=find(manifest.Status=="success");
    if isempty(rows), continue; end
    parts=cell(numel(rows),4);
    for index=1:numel(rows)
        row=rows(index); id=manifest.RunID(row); hash=manifest.ImplementationHash(row);
        checkpoint=fullfile(folder,'jobs',char(id+"_"+extractBefore(hash,13)+".mat"));
        saved=load(checkpoint,'protocol','c','exports');
        if string(saved.protocol.ImplementationHash)~=hash || string(saved.c.RunID)~=id
            error('native:Provenance','Manifest/checkpoint mismatch: %s.',id);
        end
        fields={'predictions','metrics','diagnostics','parameters'};
        for j=1:4
            item=saved.exports.(fields{j});
            if any(item.RunID~=id), error('native:Provenance','Wrong stored table RunID.'); end
            item.ImplementationHash=repmat(hash,height(item),1);
            parts{index,j}=item;
        end
    end
    names={'Forecast_Predictions','Forecast_Metrics','Filter_Diagnostics','Parameter_Trajectories'};
    for j=1:4
        value=vertcat(parts{:,j});
        writetable(value,fullfile(folder,[names{j} '.csv']));
    end
    fitPath=fullfile(folder,'Fit_Diagnostics.csv');
    if isfile(fitPath)
        fits=readtable(fitPath,'TextType','string');
        [found,location]=ismember(fits.RunID,manifest.RunID);
        if ~all(found) || any(manifest.Status(location)~="success")
            error('native:Provenance','Initializer table has undeclared runs.');
        end
        fits.ImplementationHash=manifest.ImplementationHash(location);
        writetable(fits,fitPath);
    end
    workbook=fullfile(folder,'Native_Forecast_Results.xlsx');
    writetable(vertcat(parts{:,2}),workbook,'Sheet','Metrics','WriteMode','overwritesheet');
    if isfile(fitPath), writetable(fits,workbook,'Sheet','Fit_Diagnostics','WriteMode','overwritesheet'); end
end
native_forecast_summary(resultsRoot);
end
