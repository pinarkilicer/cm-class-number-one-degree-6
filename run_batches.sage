import os

@parallel(ncpus=10)
def run_bash_command(one_command):
    return os.system(one_command)

def batch_done(path):
    return os.path.exists(path) and "Done" in open(path).read().split("\n")[-3:]

def do_the_computation(batch_length=10**8, starting_batch=0, end_batch=99):
    exponent = len(str(batch_length)) - 1

    list_of_bash_commands = []

    for a in range(starting_batch, end_batch + 1):
        start_idx = a * batch_length
        end_idx = (a + 1) * batch_length - 1

        output_file = f"/....DIRECTORY.../sextic_CM_cl1_batch_{a}_batch_size_10^{exponent}"
        if batch_done(output_file):
            print(f"skip [{start_idx},{end_idx}]")
            continue
        print(f"[{start_idx},{end_idx}]")

        # install https://www.math.u-bordeaux.fr/~kbelabas/research/cubic.html
        cmd = (
            f"(/....DIRECTORY.../cubic-1.3/./cubic [{start_idx},{end_idx}] | "
            f"magma -b /....DIRECTORY.../sexticCM.m > "
            f"{output_file} 2> {output_file}.log) "
            f"&& echo \"Done\" >> {output_file}"
        )
        list_of_bash_commands.append(cmd)

    for (args, kwargs), status in run_bash_command(list_of_bash_commands):
        print("exit", os.waitstatus_to_exitcode(status), ":", args[0][:100])

do_the_computation()
