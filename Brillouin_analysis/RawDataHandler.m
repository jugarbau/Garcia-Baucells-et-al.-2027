classdef RawDataHandler < handle
    %UNTITLED Summary of this class goes here
    %   Detailed explanation goes here
    
    properties 
        rawdata_fileID;
        reference_fileID;
        csv_file;
        
        N_rawdata; raw_width; raw_height;
        N_reference; ref_width; ref_height;
    end
    
    methods
        function [obj, N_rawdata, N_reference] = RawDataHandler(folder)
            tmp = strsplit(folder,'/');
            filename = tmp{end};            
            
            obj.csv_file = strcat(folder, '/', filename, '_BrillouinData.csv');
            if ~exist(obj.csv_file, 'file')
                error("Cannot find the CSV file");
            else
                tmp = dlmread(obj.csv_file,'\t',1,0);
                N_points=tmp(end,1)+1;
                N_ref=tmp(end,11)+2;
            end
            
            tmp=strcat(folder, '/', filename, '_RawBrillouinCameraImages');
            if exist(tmp, 'file')
                obj.rawdata_fileID = fopen(tmp);
                [N_rawdata, obj.raw_width, obj.raw_height, fileSize]=getImages_info(obj,obj.rawdata_fileID);
                if N_points~=N_rawdata
                    warning('The raw data are affected by the Labiew bug')
                    N_rawdata = N_points;
                    [obj.raw_width, obj.raw_height]=BUGFIX_get_width_height(obj,fileSize,N_points, obj.raw_width, obj.raw_height);
                end
                obj.N_rawdata=N_rawdata;
            else
                error("Cannot find the file for the raw data");
            end
            tmp=strcat(folder, '/', filename, '_RawReferenceImages');
            if exist(tmp, 'file')
                obj.reference_fileID=fopen(tmp);                
                [N_reference, obj.ref_width, obj.ref_height, fileSize]=getImages_info(obj,obj.reference_fileID);
                if N_ref~=N_reference
                    warning('The reference data are affected by the Labiew bug')
                    N_reference = N_ref;
                    [obj.ref_width, obj.ref_height]=BUGFIX_get_width_height(obj,fileSize,N_ref, obj.ref_width, obj.ref_height);
                    if obj.ref_width~=obj.raw_width || obj.ref_height~=obj.raw_height
                        error('The width/height of the reference images is different from the raw data')
                    end
                end
                obj.N_reference=N_reference;
            else
                error("Cannot find the file for the reference data");
            end
        end
        
        function img = readReferenceImage(obj,index)
            if index<1 || index>obj.N_reference
                error("Index not valid");
            end
            img = readImage(obj,index, obj.reference_fileID, obj.ref_width, obj.ref_height);
        end
        function img = readRawImage(obj,index)            
            if index<1 || index>obj.N_rawdata
                error("Index not valid");
            end
            img = readImage(obj,index, obj.rawdata_fileID, obj.raw_width, obj.raw_height);
        end
        
        function [x, y, z, nX, nY, nZ] = getXYZ(obj)            
            tmp = dlmread(obj.csv_file,'\t',1,0);
            x=tmp(:,2);y=tmp(:,3);z=tmp(:,4);
            
            nX = numel(unique(x)); dX = max(x)/(nX-1);
            nY = numel(unique(y)); dY = max(y)/(nY-1);
            nZ = numel(unique(z)); dZ = max(z)/(nZ-1);
        end
        
        function [N_ref] = getN_reference(obj) 
            N_ref=obj.N_reference;
        end
        
        function tbl = getCSVtable(obj)
            tbl = dlmread(obj.csv_file,'\t',1,0);
        end
        
        function delete(obj)
            fclose(obj.rawdata_fileID);
            fclose(obj.reference_fileID);
        end        
 
    end
    
    methods (Access = private)
        function [N, width, height, fileSize] = getImages_info(obj,fileID)
            
                fseek(fileID, 0, 'eof');
                fileSize = (ftell(fileID)-9)/2;
                %get width, height and number of frames
                fseek(fileID,0,'bof');
                tmp = fread(fileID, 2, 'uint32', 0, 'b' );    
                width = tmp(1);
                height = tmp(2);

                N = fileSize/(width*height);
        end
        
        function img = readImage(obj,index, fileID, width, height)
                
                i=index-1;
                N=width*height;
                fseek(fileID, 9+2*N*i, 'bof');

                img = fread(fileID, N, 'uint16', 0, 'b' );
                img = double(reshape(img, height, width));
        end
        
        function [width, height] = BUGFIX_get_width_height(obj,fileSize, N, max_width, max_height)
            p=fileSize/N;
            if ~isinteger(p)
                error('The data seem to be corrupted')
            end
            i=1;
            for h=(max_height-6):max_height
                w = p/h;
                if isinteger(w) && w<=max_width
                    height(i)=h;
                    width(i)=w;
                    i=i+1;
                end
            end
%             [~,i]=min(abs(height-width));
%             height=height(i);
%             width=width(i);
            height=height(end);
            width=width(end);

        end
        
    end
end

function r=isinteger(x)
    r= x==floor(x);
end
