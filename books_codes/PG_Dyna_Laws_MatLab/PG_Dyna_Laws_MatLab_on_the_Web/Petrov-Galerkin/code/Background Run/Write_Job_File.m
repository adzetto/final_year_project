function  Write_Job_File(DAT,job,k_job)

% fid = fopen ('jobs_batch.txt','a');
% fprintf(fid,...
%    '\n%s %7d %7d %7d %7d %7d %7d %9d %7d',datestr(now),k_job,job.ID,...
%    auto.input.problem,auto.input.comp{1},auto.input.comp{2},...
%     auto.input.flag_cont_simul,auto.i_curr,auto.nstep);
% 
% 
% fclose(fid);

fid = fopen ('jobs_batch.txt','a');
fprintf(fid,...
   '\n%s %7d %7d',datestr(now),k_job,job.ID);


fclose(fid);

end