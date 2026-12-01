#define _GNU_SOURCE
#include <dlfcn.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

/*
 * High-water mark of regular-file bytes passed to fwrite in this process.
 *
 * libR calls fwrite@GLIBC_2.2.5. glibc's fwrite does not go through the
 * public write() symbol, so interposing write() does not see utils::unzip.
 * The mark is kept even if the file is removed before the process exits.
 *
 * EDGELIST_WATCH_LOG is a directory. Each process writes <dir>/<pid>.
 * EDGELIST_WATCH_PREFIX, when set, ignores files outside that directory.
 */

static char logdir[512];
static char prefix[512];
static int in_hook = 0;
static unsigned long long high_water = 0;
static unsigned long long base_size[4096];
static unsigned long long wrote[4096];
static int tracked[4096];

static void publish(void) {
  if (logdir[0] == '\0') return;
  char path[576];
  snprintf(path, sizeof(path), "%s/%d", logdir, (int)getpid());
  int (*real_open)(const char *, int, ...) = dlsym(RTLD_NEXT, "open");
  ssize_t (*real_write)(int, const void *, size_t) = dlsym(RTLD_NEXT, "write");
  int (*real_close)(int) = dlsym(RTLD_NEXT, "close");
  if (!real_open || !real_write || !real_close) return;
  int fd = real_open(path, O_WRONLY | O_CREAT | O_TRUNC, 0644);
  if (fd < 0) return;
  char buf[64];
  int n = snprintf(buf, sizeof(buf), "%llu\n", high_water);
  if (n > 0) real_write(fd, buf, (size_t)n);
  real_close(fd);
}

static int under_prefix(int fd) {
  if (prefix[0] == '\0') return 1;
  char link[64];
  char path[4096];
  snprintf(link, sizeof(link), "/proc/self/fd/%d", fd);
  ssize_t n = readlink(link, path, sizeof(path) - 1);
  if (n < 0) return 0;
  path[n] = '\0';
  size_t len = strlen(prefix);
  if (strncmp(path, prefix, len) != 0) return 0;
  return path[len] == '\0' || path[len] == '/';
}

static void note_bytes(int fd, unsigned long long n) {
  struct stat st;
  if (in_hook || fd < 0 || fd >= 4096 || n == 0) return;
  in_hook = 1;
  if (!tracked[fd]) {
    if (fstat(fd, &st) != 0 || !S_ISREG(st.st_mode) || !under_prefix(fd)) {
      in_hook = 0;
      return;
    }
    tracked[fd] = 1;
    base_size[fd] = (unsigned long long)st.st_size;
    wrote[fd] = 0;
  }
  wrote[fd] += n;
  unsigned long long sz = base_size[fd] + wrote[fd];
  if (sz > high_water) {
    high_water = sz;
    publish();
  }
  in_hook = 0;
}

__attribute__((constructor)) static void edgelist_watch_init(void) {
  const char *log = getenv("EDGELIST_WATCH_LOG");
  const char *root = getenv("EDGELIST_WATCH_PREFIX");
  if (log) snprintf(logdir, sizeof(logdir), "%s", log);
  if (root) snprintf(prefix, sizeof(prefix), "%s", root);
}

__attribute__((destructor)) static void edgelist_watch_fini(void) {
  publish();
}

size_t fwrite(const void *ptr, size_t size, size_t nmemb, FILE *stream) {
  size_t (*real_fwrite)(const void *, size_t, size_t, FILE *) =
      dlsym(RTLD_NEXT, "fwrite");
  size_t n = real_fwrite(ptr, size, nmemb, stream);
  if (n > 0 && stream) {
    note_bytes(fileno(stream), (unsigned long long)n * (unsigned long long)size);
  }
  return n;
}

__asm__(".symver fwrite,fwrite@GLIBC_2.2.5");
