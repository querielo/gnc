/* POSIX process measurement. A tiny post-exec parent avoids counting the
 * calling Python process's inherited RSS in the measured child. Linux rss: KiB. */
#define _GNU_SOURCE
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>
int main(int argc, char **argv) {
    if (argc < 3) return 2;
    struct timespec begin, end;
    struct rusage usage;
    int status;
    clock_gettime(CLOCK_MONOTONIC, &begin);
    pid_t pid=fork();
    if (pid<0) return 3;
    if (pid==0) { execvp(argv[2], &argv[2]); perror("execvp"); _exit(127); }
    while(wait4(pid,&status,0,&usage)<0) { if(errno!=EINTR)return 4; }
    clock_gettime(CLOCK_MONOTONIC,&end);
    FILE *f=fopen(argv[1],"w");
    if(!f)return 5;
    double ms=(end.tv_sec-begin.tv_sec)*1000.0+(end.tv_nsec-begin.tv_nsec)/1e6;
    fprintf(f,"%.9f %ld\n",ms,usage.ru_maxrss);
    if(fclose(f))return 6;
    return WIFEXITED(status)? WEXITSTATUS(status):128+WTERMSIG(status);
}
