% This code is used to save the logs generated during code execution
function record_log(progName)
% progFullPath = mfilename('fullpath');
% [progDir, progName, progExt] = fileparts(progFullPath);
logFile = fullfile(pwd, 'log', ['run_', progName, '_', char(datetime('now','Format','yyyyMMdd_HHmmss')), '.log']);
diary(logFile); 

end