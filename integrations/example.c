/* Run a text command against the installed library. */
#include <stdio.h>
#include <gnc.h>

int main(int argc, char **argv) {
    char *output = NULL, *error = NULL;
    int status = gnc_run_cli_capture(argc, (const char *const *)argv, &output, &error);
    if (output) fputs(output, stdout);
    if (error) fputs(error, stderr);
    gnc_free_string(output);
    gnc_free_string(error);
    return status;
}
