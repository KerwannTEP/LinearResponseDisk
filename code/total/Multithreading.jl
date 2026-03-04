function get_pos_threadid()

    list_threadid = zeros(Int64, Threads.nthreads())
    Threads.@threads :static for i=1:Threads.nthreads()
        list_threadid[i] = Threads.threadid()
    end

    pos_threadid = Dict(tid => i for (i, tid) in enumerate(list_threadid))
    return pos_threadid

end