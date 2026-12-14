function buildAllCasadi()
% Generates all 4 combinations of Dynamics, Direction (uop), and
% Hamiltonian (Hop) casadi files. If files exist, they will not be
% generated.

    requireCasadi();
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
            outputPrefix + "CasadiDynamics.casadi"
            outputPrefix + "CasadiDirection.casadi"
            outputPrefix + "CasadiHamiltonian.casadi"
            outputPrefix + "CasadiSTM.casadi"
            outputPrefix + "CasadiSwitching.casadi"
            ];

        if all(isfile(files))
            fprintf("Already generated: %s\n", prefix);
            continue
        end

        if coordinates == "cartesian"
            buildCartesianCasadi(method, outputPrefix);
        else
            buildMEECasadi(method, outputPrefix);
        end
    end
end
