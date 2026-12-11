function data = readBinaryDoc(S, doc, filename, dataType)
% READBINARYDOC - Read all of a binary file of an ndi.document
%
% DATA = vis.oridir.cellmap.readBinaryDoc(S, DOC, FILENAME, DATATYPE)
%
% Reads the file FILENAME of the ndi.document DOC of the ndi.session S as a
% column of little-endian values of the type DATATYPE (default 'double').

    arguments
        S (1,1)
        doc (1,1)
        filename (1,:) char
        dataType (1,:) char = 'double'
    end

    binobj = S.database_openbinarydoc(doc, filename);
    closeIt = onCleanup(@() S.database_closebinarydoc(binobj));
    fid = fopen(binobj.fullpathfilename, 'r', 'ieee-le');
    if fid < 0
        error('vis:oridir:cellmap:readBinaryDoc:CannotOpen', 'Could not open %s of document %s.', filename, doc.id());
    end
    data = fread(fid, Inf, [dataType '=>double']);
    fclose(fid);
end
