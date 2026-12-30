function c = studySettings()
persistent saved
if isempty(saved)
    file = fullfile(fileparts(fileparts(mfilename('fullpath'))),'config','study.json');
    saved=jsondecode(fileread(file));
end
c=saved;
end
