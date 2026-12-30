function runPart(job,folder)
c=studySettings();rng(c.random_seed,'twister');
if ~isfolder(folder),mkdir(folder);end
fprintf('MATLAB | %s | licence %d | seed %d\n',computer,license('test','MATLAB'),c.random_seed)
switch string(job)
    case "modules"
        rep=runtests(fileparts(mfilename('fullpath')));
        t=table(string({rep.Name})',[rep.Passed]',[rep.Failed]',[rep.Incomplete]',[rep.Duration]', ...
          'VariableNames',{'test','passed','failed','incomplete','seconds'});
        writetable(t,fullfile(folder,'matlab_tests.csv'));
        assertSuccess(rep)
        fprintf('Successful module tests %d\n',numel(rep))
    case "smoke"
        projectionAudit(folder);transferChecks(folder);traceAudit(folder);jointEvidence(folder);
        trialGrid(folder,"smoke");mixedGrid(folder,"smoke");
        branchCheck(folder);amplitudeAudit(folder,true);libraryDemand(folder,true);additionalCases(folder,true);
    case "baseline"
        projectionAudit(folder);transferChecks(folder);traceAudit(folder);jointEvidence(folder);
        trialGrid(folder,"coarse");trialGrid(folder,"primary");trialGrid(folder,"fine");
    case "variants"
        modelChecks(folder)
    case "asymmetry"
        mixedGrid(folder,"primary");mixedGrid(folder,"fine");
    case "optima"
        verifySearch(folder);
    case "enclosures"
        globalAudit(folder,c.checks.refine_relative);
        transferAudit(folder,c.checks.refine_relative);
    case "mechanism"
        gravityAudit(folder);demandAudit(folder);
    case "branches"
        branchCheck(folder);
    case "amplitudes"
        amplitudeAudit(folder);
    case "capacity"
        libraryDemand(folder);
    case "extensions"
        additionalCases(folder);
    otherwise
        error('Unknown job %s',job)
end
fprintf('Completed %s\n',job)
end
