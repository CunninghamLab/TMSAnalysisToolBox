%Multiple Files with different numChannels
%Inputs: app data
%Outputs: BTitlesData - titles for each block, UniqueTitles- all the unique titles

%12/9/26 Note: this function was removed from the Fcns folder after V23, CheckMultiFileChan() still uses this function though...
%returning it to the Fcns folder

function [BTitlesData, UniqueTitles] = MultiFileDiffChan(app)

%find unique titles
AllTitles=reshape(app.Block.Titles,[],1); %all titles for all blocks
AllTitles(ismissing(AllTitles))=[]; %removing missing values
UniqueTitles=strings(1,1); e=1;
for i=1:length(AllTitles) %for each title
    CurrTitle=AllTitles(i);
    if CurrTitle~= UniqueTitles %if the title is not in the unique list, add it
        UniqueTitles(e,1)=CurrTitle;
        e=e+1;
    end
end

%reorganize data
BTitlesData=cell(length(UniqueTitles),app.numBlocks);
for i=1:app.numBlocks                           %for each block
    BData=app.Block.Data(:,i);                  %define the block data
    BTitles=app.Block.Titles(:,i);              %define the block titles
    for i2=1:length(BData)                      %for each channel (row)
        CurrData=BData{i2};                     %define current data
        CurrTitle2=BTitles(i2);                 %define current title
        for i3=1:length(UniqueTitles)           %for each unique title
            if CurrTitle2 == UniqueTitles(i3)   %check if the current title matches
                BTitlesData{i3,i}=CurrData;     %if it does add it in the corresponding row (i3)
            end
        end
    end
end




end