import os


def create_dir_if_not_exist(dirname, path='absolute'):

    if not os.path.exists(dirname):
        os.mkdir(dirname)
        print('Creating directory "{}"...' .format(dirname))
    else:
        print('Directory "{}" already exists.'.format(dirname))
      
    if path == 'absolute':
        return os.path.abspath(dirname)
    elif path == 'relative':
        return dirname
    else:
        print('create_dir_if_not_exist: Uknown path option!')


def create_new_dir(dirname, path='absolute'):

    if not os.path.exists(dirname):
        os.mkdir(dirname)
        print('Creating directory "{}"...'.format(dirname))
        if path == 'absolute':
            return os.path.abspath(dirname)
        elif path == 'relative':
            return dirname
        else:
            print('create_new_dir: Uknown path option!')

    else:
        i = 1
        while True:
            i += 1
            new_dirname = dirname + '_' + str(i)
            if os.path.exists(new_dirname):
                continue
            else:
                os.mkdir(new_dirname)
                print('Directory "{}" already exists.'.format(dirname))
                print('Creating instead directory "{}"...'.format(new_dirname))
                if path == 'absolute':
                    return os.path.abspath(new_dirname)
                elif path == 'relative':
                    return new_dirname
                else:
                    print('create_new_dir: Uknown path option!')



def create_new_filename(filename, dir_location=None, version_name=None):


    if version_name is not None:
        filename = add_string_in_front_of_last_dot(filename, '_' + version_name)

    if dir_location is not None:
        filename_w_path = os.path.join(dir_location, filename)
    else:
        filename_w_path = filename

    if not os.path.exists(filename_w_path):
        return filename
    else:

        
        i = 0
        while True:
            i += 1
            add = '_v' + str(i)
            new_filename = add_string_in_front_of_last_dot(filename, add)
            if dir_location is not None:
                new_filename_w_path = os.path.join(dir_location, new_filename)
            else:
                new_filename_w_path = new_filename

            if os.path.exists(new_filename_w_path):
                continue
            else:
                return new_filename


def add_string_in_front_of_last_dot(string, part_to_add):

    try:
        last_dot = len(string) - 1 - string[::-1].index('.')
    except ValueError:
        last_dot = len(string)

    return string[0:last_dot] + part_to_add + string[last_dot:]
