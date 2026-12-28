#ifndef ERF_GTEST_FULL_DISK_H_
#define ERF_GTEST_FULL_DISK_H_
/**
 * Runs a function while no file of this process can grow, as on a full disk: a write fails when the
 * stream's buffer is written out, not when it is filled. POSIX only (ERF_GTEST_HAS_FULL_DISK).
 */
#ifndef _WIN32
#define ERF_GTEST_HAS_FULL_DISK 1
#include <csignal>
#include <sys/resource.h>

namespace erf_gtest {

struct FullDisk
{
    FullDisk ()
    {
        m_signal = std::signal(SIGXFSZ, SIG_IGN);
        getrlimit(RLIMIT_FSIZE, &m_old);
        rlimit none = m_old;
        none.rlim_cur = 0;
        m_on = (setrlimit(RLIMIT_FSIZE, &none) == 0);
    }
    ~FullDisk ()
    {
        setrlimit(RLIMIT_FSIZE, &m_old);
        std::signal(SIGXFSZ, m_signal);
    }
    FullDisk (const FullDisk&) = delete;
    FullDisk& operator= (const FullDisk&) = delete;
    FullDisk (FullDisk&&) = delete;
    FullDisk& operator= (FullDisk&&) = delete;
    bool on () const { return m_on; }
private:
    rlimit m_old{};
    void (*m_signal)(int) = nullptr;
    bool m_on = false;
};

} // namespace erf_gtest
#endif
#endif
