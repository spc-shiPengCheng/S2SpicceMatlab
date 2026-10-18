%%%%%%%%%%%%%%%%%%%
%%% author: spc
%%% description: simulate spice netlist.
%%%%%%%%%%%%%%%%%%


% % Windows 示例
% ngspice_exe = 'D:\Fork\VectorFitting\Qt\Library\ngspice-46_64\Spice64\bin\ngspice_con.exe';  % 修改成你的实际路径
% % 设置网表文件路径
% cirFile = './tempSpiceS12S22.cir';
% cmd = ['"' ngspice_exe '" -b "' cirFile '"'];
% [status, cmdout] = system(cmd);




simulationFreqMin = 1;
simulationFreqMax = 5e8;


spiceFilePath = './testNew.cir';
poaa = 1;
sparametrRISpice = {};
            
            % QFile input(spiceFilePath);
            if ~exist(spiceFilePath, 'file')
                return;
            end
            
            fidInput = fopen(spiceFilePath, 'r');
            if fidInput == -1
                return;
            end
            
            % Get netlist name (completeBaseName)
            [~, netlistName, ~] = fileparts(spiceFilePath);
            
            portList = {};
            while ~feof(fidInput)
                line = strtrim(fgetl(fidInput));
                if contains(line, [".SUBCKT "+ netlistName])
                    mainSubckt = strsplit(line, ' ');
                    % portList = mainSubckt.mid(2);
                    if length(mainSubckt) > 2
                        portList = mainSubckt(3:end);
                    end
                end
            end
            
            portNum = length(portList);
            % sparametrRISpice.resize(201,std::vector<std::vector<std::complex<double>>>(portNum, std::vector<std::complex<double>>(portNum,0)));
            % Matlab 3D array: [frequencyIndex, row, col]
            sparametrRISpice = complex(zeros(201, portNum, portNum));
            
            currentPortIndex = 1; % Matlab is 1-indexed
            for p = 1:length(portList)
                portName = portList{p};
                % QString portIndex = portName.mid(1);
                % Assuming portName is like "P1", mid(1) gets "1"
                portIndexStr = portName(2:end);
                
                % 创建临时文件;
                tempFilePath = "./tempSpice"+ num2str(poaa) +".cir";
                poaa = poaa + 1;
                
                % Re-open input for reading from start
                fseek(fidInput, 0, 'bof');
                
                fidTemp = fopen(tempFilePath, 'w');
                if fidTemp == -1
                    fclose(fidInput);
                    return;
                end
                
                while ~feof(fidInput)
                    line = fgetl(fidInput);
                    if contains(line, [".SUBCKT "+ netlistName])
                        fprintf(fidTemp, 'Vin%s %s 0 DC 0 AC 1\n', portIndexStr, portName);
                        for portIndexCol = 1:length(portList)
                            if ~strcmp(portIndexStr, num2str(portIndexCol))
                                fprintf(fidTemp, 'Vin%d p%d 0 DC 0 AC 0\n', portIndexCol, portIndexCol);
                            end
                        end
                    elseif contains(line, [".ENDS "+ netlistName])
                        fprintf(fidTemp, '.control\n');
                        % ac lin 201 freqStart freqEnd
                        fprintf(fidTemp, 'ac lin 201 %e %e\n', simulationFreqMin, simulationFreqMax);
                        fprintf(fidTemp, 'let Z0 = 50\n');
                        
                        for portIndexCol = 1:length(portList)
                            if strcmp(num2str(portIndexCol), portIndexStr)
                                fprintf(fidTemp, 'let Vport%d = v(%s)\n', portIndexCol, portName);
                                fprintf(fidTemp, 'let Iin%d = i(V%d)\n', portIndexCol, portIndexCol);
                                fprintf(fidTemp, 'let a%d = (Vport%d + Z0*Iin%d) / (2*sqrt(Z0))\n', portIndexCol, portIndexCol, portIndexCol);
                                fprintf(fidTemp, 'let b%d = (Vport%d - Z0*Iin%d) / (2*sqrt(Z0))\n', portIndexCol, portIndexCol, portIndexCol);
                                fprintf(fidTemp, 'let S%d%s = b%d / a%d   \n', portIndexCol, portIndexStr, portIndexCol, portIndexCol);
                                fprintf(fidTemp, 'wrdata s%d%s_result.txt real(S%d%s) imag(S%d%s)\n', portIndexCol, portIndexStr, portIndexCol, portIndexStr, portIndexCol, portIndexStr);
                            else
                                fprintf(fidTemp, 'let Vport%d = v(%s)\n', portIndexCol, portName);
                                fprintf(fidTemp, 'let Iin%d = i(V%d)\n', portIndexCol, portIndexCol);
                                fprintf(fidTemp, 'let a%d = (Vport%d) / (2*sqrt(Z0))\n', portIndexCol, portIndexCol);
                                fprintf(fidTemp, 'let b%d = (-Z0*Iin%d) / (2*sqrt(Z0))\n', portIndexCol, portIndexCol);
                                fprintf(fidTemp, 'let S%d%s = b%d / a%d   \n', portIndexCol, portIndexStr, portIndexCol, portIndexCol);
                                fprintf(fidTemp, 'wrdata s%d%s_result.txt real(S%d%s) imag(S%d%s)\n', portIndexCol, portIndexStr, portIndexCol, portIndexStr, portIndexCol, portIndexStr);
                            end
                        end
                        fprintf(fidTemp, '.endc\n');
                        fprintf(fidTemp, '.end\n');
                    else
                        fprintf(fidTemp, '%s\n', line);
                    end
                end
                
                fclose(fidTemp);
                
                % Run ngspice
                ngspice_exe = 'D:/Fork/VectorFitting/Qt/Library/ngspice-46_64/Spice64/bin/ngspice_con.exe';
cmd = ['"' ngspice_exe '" -b "' char(tempFilePath) '"'];
[status, cmdout] = system(cmd);
                
                if status ~= 0
                    disp(['ngspice failed: ', cmdout]);
                end
                
                % appDir = QCoreApplication::applicationDirPath();
                % appDir = pwd; % In Matlab, usually the current directory or where the script runs
                
                for portIndexCol = 1:length(portList)
                    fileName = sprintf('./s%d%s_result.txt', portIndexCol, portIndexStr);
                    appDirNew = fileName;
                    
                    % Check if file exists before reading
                    if exist(appDirNew, 'file')
                        % readColumn(appDirNew, 0, " ");
                        % In the C++ code: res1 (col 0), res2 (col 1), res4 (col 3)
                        % ngspice wrdata format: freq real(S) freq imag(S) ... or similar
                        % Based on C++: col 1 is real, col 3 is imag
                        data = readtable(appDirNew);
                        
                        % res2 is col 1 (index 2 in Matlab), res4 is col 3 (index 4 in Matlab)
                        % Note: readmatrix might handle delimiters differently if multiple spaces exist
                        % If readmatrix fails, use a custom helper
                        realPart = data{:, 2};
                        imagPart = data{:, 4};
                        
                        for i = 1:length(realPart)
                            if i <= 201
                                sparametrRISpice(i, portIndexCol, currentPortIndex) = complex(realPart(i), imagPart(i));
                            end
                        end
                        delete(appDirNew);
                    end
                end
                
                currentPortIndex = currentPortIndex + 1;
            end
            
            fclose(fidInput);
            
            
            
        

        
