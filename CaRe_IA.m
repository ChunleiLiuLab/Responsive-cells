% Tiffany Tran
% Updated 18 March 2026

%%% Input table with M rows and N columns(2):
Data= readtable(['DATAFILE_HERE.csv']);                                % input datafile (csv format)
[M, N]= size(Data);
Data = table2array(Data);
%%% To convert table into an array and remove NaN values
DataNoNaN= cell(1, N);
for c= 1:N                                                                          % c = column
    DataNoNaN{c}= Data(:,c);
    DataNoNaN{c}(isnan(DataNoNaN{c}))= '';
end

%% For each cell, combine the values of the conditions (No RF and RF) 
%%% randomize the values and labels for each
cells= cell(1, N/2);                                                                % N/2 because each context has 2 conditions
proportion= zeros(1, N/2);
comparison= zeros(1, N/2);
tf = zeros(1, N/2);
zval= zeros(1, N/2);

cellNumber= 0;                                                                      
for cc= 1:2:N                                                                       % cc= cell
    % concatenated NoRF RF
    cellNumber= cellNumber+1;
    cells{cellNumber}= [DataNoNaN{cc}; DataNoNaN{cc+1}];                            % group by cell for all conditions
    labels= [zeros(length(DataNoNaN{cc}),1); ones(length(DataNoNaN{cc+1}),1)];                 

    %%% will need to iterate this 10k times:
    MeanDifference= zeros(10000, 1);
    for k = 1:10000
        % shuffle
        idx= randperm(length(cells{cellNumber}));                                       % randomly shuffle the values between conditions per cell to have the same size as original
        shuffled= cells{cellNumber}(idx);                                               % for the shuffled values, find the value that it corresponds to in the cocatenated dataset

        idx2= randperm(length(cells{cellNumber}));                                      % random shuffling of the values again and now we will use this random shuffling to assign labels
        shuffled_labels= labels(idx2);                                                  % save the shuffled labels (zero and ones)

        % to identify new pseudogroups of data
        idxNoRF=find(shuffled_labels == 0);                                             % from the shuffled dataset, find the values of those with label of 0 (No RF)
        pseudoNoRF=shuffled(idxNoRF);

        idxRF= find(shuffled_labels == 1);                                              % from the shuffled dataset, find the values of those with label of 1 (RF)
        pseudoRF=shuffled(idxRF);

        % calculate the mean of each sample and the difference between the samples
        MeanDifference(k) = mean(pseudoRF) - mean (pseudoNoRF);
    end

    %%% Compile 10k iterations of the differences in means and plot null distrib
    figure;
    hold on;
    histogram(MeanDifference);

    Observed_MeanDifference = mean(DataNoNaN{cc+1}) - mean(DataNoNaN{cc});              % find the observed mean difference for each cell
    xline(Observed_MeanDifference, 'r', 'LineWidth', 1.2);

    title(sprintf('Null Distribution AUC Cell %i', cellNumber));                        
    % waitforbuttonpress;
    
    %% Find the p-value (number of measurements at or greater than the
    %%% observed mean difference / total measurements)
    Extreme_values = ge(MeanDifference, Observed_MeanDifference);                          % look at the null distribution - how many measurements more extreme than this
    count = length(find(Extreme_values == 1));                                              % count the number of times that there are values that are more extreme (per cell)
    proportion(cellNumber) = count/10000;                                                   % Find the proportion of the 10k iterations where this is true (p-value)

    %%% Find which cells have the proportion less than alpha value (0.05)
    comparison(cellNumber) = proportion(cellNumber) < 0.05;                                 % comparison of proportion for each cell
    tf = comparison;                                                                        % Forms list of cells (true/false) for comparison
    
  % %% Will need to standardize the observed difference in the mean of the parameter by the variance in the null distribution (MeanDifference)
  %   %%% there are 10k measurements in the null distribution. 
  %   %%% Now, calculate the z score and save the z score values for the responsive vs non-responsive cells
  
    if ~isnan(MeanDifference)                                
            zscore(MeanDifference);
            mu=mean(MeanDifference);
            sigma=std(MeanDifference);
            zval(cellNumber)=((Observed_MeanDifference-mu)/sigma);
    else
            zval(cellNumber)="X";
    end
            
end
%% Count the number of cells that are less than proportion (& which ones) 
NumSigCells=sum(tf)                                                                   % Number of significant cells
TotNumCells=length(tf)                                                                % Total number of cells
ListSigCells=find(tf == 1)                                                            % Which cells were significant, includes cells without detected events  
ListNotSigCells=find(tf==0)                                                           % Which cells were not significant = not responsive

Cells_NoDetectedEvents = ListSigCells(isnan(zval(ListSigCells)));                     % Which cells did not have any detected events0
Cells_Responsive = ListSigCells(~isnan(zval(ListSigCells)));                          % Which cells were significant only. Not including cells without detected events

ZscoresR = table;                                                                 % Zscores for responsive cells 
ZscoresR.ResponsiveCells = Cells_Responsive.';                                      % transpose the data from rows to columns
ZscoresR.ZvaluesResponsive = zval(Cells_Responsive).';
ZscoresN = table;                                                                 % Zscores for not responsive cells
ZscoresN.NotResponsiveCells = ListNotSigCells.';                                    % transpose the data from rows to columns
ZscoresN.ZvaluesNotResponsive = zval(ListNotSigCells).';
ZscoresR, ZscoresN

List_NoEvents = table(Cells_NoDetectedEvents(:),'VariableNames', {'CellIndex'});          % Format so consistent with other conditions

filename = "PermutationTest_Output.xlsx"                                         % Save output file as an excel document
writetable(ZscoresN,filename,"Sheet","NonResponsive");                                     % save non-responsive cells and zscores in sheet 1
writetable(ZscoresR,filename,"Sheet","Responsive");                                        % save responsive cells and zscores in sheet 2 
writetable(List_NoEvents, filename, "Sheet", "No Events");                                           % save cells without detected events in sheet 3 
