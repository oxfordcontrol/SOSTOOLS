function prob = Sedumi2Mosek(A,b,c,K)
% Sedumi2Mosek --- Convert Sedumi inputs to the MOSEK prob format.
%
% prob = Sedumi2Mosek(A,b,c,K)
%
% Description: The Sedumi SDP is defined as
% min c^T x :
% Ax=b
% x_i \in K_i
% The elements of K are: K.f=free, K.l=PO, K.q=Lor, K.r=R Lor, K.s=SDP
% We will assume only K.f, K.l and K.s are non-empty. quadratic constraints
% will return an error.
%
% The mosek SDP format is
% min c^Tx + \sum_i <C_i,X_i>
% lbi \le a^Tx + \sum_j <A_(ij),X_j> \le ubi,
%
% which is all contained in the prob structure.
%
% Inputs:
% 
% A: An m x n matrix
% b: A length m column vector
% c: A length n column vector
% K: is the cone structure from the Sedumi input format.
%
% prob: is the input structure accepted by MOSEK
%
% NOTES:
% For support, contact M. Peet, Arizona State University at mpeet@asu.edu,
% S. Shivakumar at sshivak8@asu.edu, or Declan Jagt at djagt@asu.edu

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copyright (C)2021  M. Peet, S. Shivakumar, D. Jagt
%
% This program is free software; you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation; either version 2 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program; if not, write to the Free Software
% Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% If you modify this code, document all changes carefully and include date
% authorship, and a brief description of modifications
%
% 04/24/14 - MP - initial coding

% A Sedumi to Mosek converter
% changed sparse construction for faster conversion, SS - 7/20/2021
% 09/26/26 - MMP - Build bara per psd block from the block's nonzeros, not
%   row by row (replaces the cellfun construction of SS, 7/20/2021);

if (isfield(K,'q') && any(K.q>0)) || (isfield(K,'r') && any(K.r>0))
    error('K.q and K.r are supposed to be empty')
else
    if isfield(K,'q')
        K.q = rmfield(K,'q');
    end
    if isfield(K,'r')
        K.r = rmfield(K,'r');
    end
end

if ~isfield(K,'f')
    K.f=[];
end
if ~isfield(K,'l')
    K.l=[];
end
nf=sum(K.f); nl=sum(K.l);

Kindex = nf+nl+cumsum([0 (K.s).^2])+1; % vector with the starting indices of the SDP variables
n=size(A,2);
m=size(A,1);

nsdpvar=length(K.s);


lpA=A(:,1:(Kindex(1)-1));
lpc=c(1:(Kindex(1)-1));

% The structure is stored in prob
prob.barc.subj=[];
prob.barc.subk=[];
prob.barc.subl=[];
prob.barc.val=[];

prob.bara.subi=[];
prob.bara.subj=[];
prob.bara.subk=[];
prob.bara.subl=[];
prob.bara.val=[];

prob2.bara.subi=[];
prob2.bara.subj=[];
prob2.bara.subk=[];
prob2.bara.subl=[];
prob2.bara.val=[];
% bara pieces per block, joined once after the loop                         % MMP, 09/26/2026
Bi = cell(1,nsdpvar);  Bj = Bi;  Bk = Bi;  Bl = Bi;  Bv = Bi;
for j=1:nsdpvar
    temp=mat(c(Kindex(j):(Kindex(j+1)-1)),K.s(j));
    [I,J,V] = find(tril(temp+temp')/2);
    prob.barc.subj=[prob.barc.subj j*ones(1,length(I))];
    prob.barc.subk=[prob.barc.subk I' ] ;
    prob.barc.subl=[prob.barc.subl J' ];
    prob.barc.val=[prob.barc.val V' ];
    clear I J V
    


% The barA matrices are formed from the rows of A
%     for i=1:m
%         barA= mat(A(i,Kindex(j):(Kindex(j+1)-1)),K.s(j));% j references the variable number (K.s(j)) and i references the ith row of A
%         [I,J,V] = find(tril(barA+barA')/2);
%         prob.bara.subi=[prob.bara.subi i*ones(1,length(I))];
%         prob.bara.subj=[prob.bara.subj j*ones(1,length(I))];
%         prob.bara.subk=[prob.bara.subk I' ];
%         prob.bara.subl=[prob.bara.subl J' ];
%         prob.bara.val=[prob.bara.val V' ];
%         clear I J V
%     end

    % Row i of A on block j is vec(X_i)'; bara holds the lower triangle of
    % (X_i+X_i')/2 for all rows at once, i outer, column-major within X_i.
    % Same operations and operand order as row by row, so bit-identical.
    if m==0,  continue,  end        % no rows: nothing to add               % MMP, 09/26/2026
    s = K.s(j);
    [kk,ll] = find(tril(true(s)));  % lower triangle k>=l, column-major
    Y = A(:,Kindex(j)-1+(ll-1)*s+kk) + A(:,Kindex(j)-1+(kk-1)*s+ll);
    Y = (Y/2).';                    % transposed: find runs i outer
    [p,ii,vv] = find(Y);
    clear Y
    kk = kk(p);  ll = ll(p);
    kk = kk(:)'; ll = ll(:)'; ii = ii(:)'; vv = vv(:)';
    Bi{j} = ii;
    Bj{j} = j*ones(1,numel(ii));
    % An empty block with s<=1 gives 0x0 pieces (skipped below), as before
    if ~isempty(vv) || s>1
        Bk{j} = kk;
        Bl{j} = ll;
        Bv{j} = vv;
    end
end
% One horzcat per field: 0x0 pieces are skipped, 1x0 ones kept              % MMP, 09/26/2026
prob2.bara.subi = [prob2.bara.subi Bi{:}];
prob2.bara.subj = [prob2.bara.subj Bj{:}];
prob2.bara.subk = [prob2.bara.subk Bk{:}];
prob2.bara.subl = [prob2.bara.subl Bl{:}];
prob2.bara.val = [prob2.bara.val Bv{:}];

prob.bara = prob2.bara;

prob.a=sparse(lpA);
prob.c=sparse(lpc);
prob.bardim=K.s;

prob.blc=b; %
prob.buc=b;

idxI = 1:nf; idxJ = ones(nf,1); vals = -inf*ones(nf,1);
M = nf+nl; N = 1;
prob.blx = sparse(idxI,idxJ,vals,M,N);
% prob.blx=sparse([-inf*ones(nf,1);zeros(nl,1)]);
prob.bux=[];

