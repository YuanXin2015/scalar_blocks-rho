#! /usr/bin/env python
# encoding: utf-8

def configure(conf):
    def get_param(varname,default):
        return getattr(Options.options,varname,'')or default


    thread_fragment='#include<thread>\nvoid f1(int n){}\nint main() {std::thread t(f1,2); t.join(); }'
    thread_libs=['','pthread']
    if conf.options.thread_libs:
        thread_libs=[conf.options.thread_libs]
    found_thread=False
    for thread_lib in thread_libs:
        try:
            conf.check_cxx(msg="Checking Thread Library " + thread_lib,
                           fragment=thread_fragment,
                           lib=thread_lib.split(),
                           uselib_store='thread',
                           use=['cxx14'])
        except conf.errors.ConfigurationError:
            continue
        else:
            found_thread=True
            break
    if not found_thread:
        conf.fatal('Could not find thread library')

def options(opt):
    thread=opt.add_option_group('Thread Options')
    thread.add_option('--thread-libs',
                       help='libraries for compiling with thread (e.g. "pthread")')
