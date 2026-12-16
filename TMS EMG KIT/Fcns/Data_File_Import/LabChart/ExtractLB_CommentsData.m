%Extract comments data from LabChart data
%Creates data for each comment based on pre and post durations
%Inputs: LabChart data, LabChart Block data, number of channels, number of comments, pre duration, post duration, samples rate
%Outputs: Comments data, number of trials for each comment type

function [AllComments,AllnumTrialsC] = ExtractLB_CommentsData(labChart_Data,Block,~,PreDur,PostDur,AllSampleRate)

numFiles=length(fieldnames(labChart_Data));
AllComments.CommentTxtOptions="";
AllComments.Data={};
AllnumTrialsC=zeros(1,numFiles);
PrevnumBlocks=0; PrevnumChannels=0; fi=1;
for f=1:numFiles

    CurrFileData=labChart_Data.(['File' num2str(f)]);
    numChannels=length(CurrFileData.datastart(:,1));
    numComments=length(CurrFileData.com(:,1));
    numBlocks=length(CurrFileData.datastart(1,:));

    Comments.CommentTxtOptions=string(CurrFileData.comtext); %text of comments
    numComTxtOpt=length(Comments.CommentTxtOptions);              %number of comment texts

    %Extract and organize data
    PreDurValue=PreDur*AllSampleRate;
    PostDurValue=PostDur*AllSampleRate;
    e=1; Data2=zeros(numChannels,length(-PreDurValue:PostDurValue)); numTrialsC=zeros(1,numComTxtOpt);
    for i2=1:numComTxtOpt %for each comment text
        for i=1:numComments %extract and save the data
            CommentInfo=CurrFileData.com(i,:);  %channel, block, frame, type of comment, comment indx in comtext
            CommentBlk=CommentInfo(2); CommentTxt=CommentInfo(5); CommentLoc=CommentInfo(3);
            if Comments.CommentTxtOptions(CommentTxt) == Comments.CommentTxtOptions(i2) %only extract data for the current comment text (numComTxtOpt)
                %Parse out desired data
                StartDiff=0; EndDiff=0;
                Start=CommentLoc-PreDurValue; End=CommentLoc+PostDurValue;
                if Start <= 0 %if start is less than zero, fill in with NaNs
                    StartDiff=-Start+1;
                    Start=1;
                end
                DataLength = length(Block.Data{PrevnumChannels+1,PrevnumBlocks+CommentBlk});
                if End > DataLength %if end is greater than the length of the data, fill with NaNs
                    EndDiff=End-DataLength;
                    End=DataLength;
                end
                Data=Block.Data(PrevnumChannels+1:PrevnumChannels+numChannels,PrevnumBlocks+CommentBlk);
                %reformat and cut data
                for i3=1:numChannels
                    Data2(i3,:)=[nan(1,StartDiff) Data{i3}(Start:End) nan(1,EndDiff)]; %fill beginning and end with NaNs if needed
                end
                Comments.Data{e,i2}=Data2; %each column is for a comment text, order of comment texts is the same
                e=e+1;
            end

        end
        numEmpty=cellfun(@isempty,Comments.Data);          %Find number of empty vectors to determine
        numTrialsC(i2)=length(find(numEmpty(:,i2) == 0));  %number of comments for each comment text
        e=1;
    end %end extract and organize data

    if f==1
        AllComments.CommentTxtOptions=Comments.CommentTxtOptions;
        AllComments.Data=Comments.Data;
        AllnumTrialsC=numTrialsC;
    else
        AllComments.CommentTxtOptions(end+1:end+length(Comments.CommentTxtOptions),1)=Comments.CommentTxtOptions;
        if length(AllComments.Data(:,1)) < length(Comments.Data(:,1))
            AllComments.Data(end+1:end+(length(Comments.Data(:,1))-length(AllComments.Data(:,1))),:)=cell((length(Comments.Data(:,1))-length(AllComments.Data(:,1))),1);
        else
            Comments.Data(end+1:end+(length(AllComments.Data(:,1))-length(Comments.Data(:,1))),:)=cell((length(AllComments.Data(:,1))-length(Comments.Data(:,1))),1);
        end
        AllComments.Data(:,end+1)=Comments.Data;
        AllnumTrialsC(1,fi+1:fi+length(numTrialsC))=numTrialsC;
        fi=fi+length(numTrialsC)+1;
    end
    PrevnumBlocks=PrevnumBlocks+numBlocks;
    PrevnumChannels=PrevnumChannels+numChannels;
end %end for each file

end