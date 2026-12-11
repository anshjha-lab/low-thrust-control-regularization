function buildAll()
% Generates all 4 combinations of Dynamics, Direction (uop), and
% Hamiltonian (Hop) symbolic files. If files exist, they will not be
% generated.

    symbolicFolder = fileparts(mfilename("fullpath")); % Filepath for this function
    generatedFolder = fullfile(symbolicFolder, "..", "Generated"); %Output filepath

    cases = {
        "cartesian", "tanh",    "cartesianTanh"
        "cartesian", "L2-norm", "cartesianL2"
        "mee",       "tanh",    "meeTanh"
        "mee",       "L2-norm", "meeL2"
        };

    for i = 1:size(cases,1)
        coordinates = cases{i,1};
        method = cases{i,2};
        prefix = cases{i,3};
        outputPrefix = fullfile(generatedFolder, prefix);

        files = [
            outputPrefix + "Dynamics.m"
            outputPrefix + "Direction.m"
            outputPrefix + "Hamiltonian.m"
            outputPrefix + "STM.m"
            outputPrefix + "Switching.m"
            ];

        if all(isfile(files))
            fprintf("Already generated: %s\n", prefix);
            continue
        end

        if coordinates == "cartesian"
            buildCartesian(method, outputPrefix);
        else
            buildMEE(method, outputPrefix);
        end
    end
end
