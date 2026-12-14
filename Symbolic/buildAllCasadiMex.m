function mexPaths = buildAllCasadiMex(force)
%BUILDALLCASADIMEX Build dynamics/STM MEX files for all four cases.
%   buildAllCasadiMex()      skips existing MEX files
%   buildAllCasadiMex(true)  rebuilds all four
%   Configure a supported compiler with mex -setup C before the first build.

    requireCasadi();

    if nargin < 1
        force = false;
    end

    projectFolder = fileparts(fileparts(mfilename('fullpath')));
    generatedFolder = fullfile(projectFolder, 'Generated');
    addpath(generatedFolder);

    prefixes = {'cartesianTanh', 'cartesianL2', 'meeTanh', 'meeL2'};
    mexPaths = strings(numel(prefixes), 1);

    originalFolder = pwd;
    restoreFolder = onCleanup(@() cd(originalFolder));
    cd(generatedFolder);

    for i = 1:numel(prefixes)
        prefix = prefixes{i};
        mexName = [prefix 'CasadiC'];

        mexPaths(i) = fullfile(generatedFolder, [mexName '.' mexext]);
        if isfile(mexPaths(i)) && ~force
            fprintf('Skipping existing MEX: %s\n', mexName);
            continue
        end

        dynamicsFile = fullfile(generatedFolder, [prefix 'CasadiDynamics.casadi']);
        stmFile = fullfile(generatedFolder, [prefix 'CasadiSTM.casadi']);

        if ~isfile(dynamicsFile) || ~isfile(stmFile)
            error('Missing CasADi dynamics or STM for %s.', prefix);
        end

        Ffun = casadi.Function.load(char(dynamicsFile));
        Afun = casadi.Function.load(char(stmFile));

        cFile = [mexName '.c'];
        generator = casadi.CodeGenerator(cFile, struct('mex', true));
        generator.add(Ffun);
        generator.add(Afun);
        generator.generate();

        mex('-output', mexName, cFile);
        fprintf('Built: %s\n', mexPaths(i));
    end
end
