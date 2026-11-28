project(
  'sideRETRO', 'c',
          version : '1.14.0',
          license : 'GPL3',
    meson_version : '>= 0.58.0',
  default_options : ['c_std=c99']
)

# Package executable
package = 'sider'

# Package name as in project
package_name = meson.project_name()

# Version template
version_t = '@version@'

# Package string as in autoheader
package_string = ' '.join([meson.project_name(), version_t])

# Package bugreport
package_bugreport = 'https://github.com/galantelab/sideRETRO/issues'

# Compiler flags
common_flags = ['-DHAVE_CONFIG_H', '-D_GNU_SOURCE']

# Set project flags and language
add_project_arguments(common_flags, language: 'c')

# Let the compiler find required libraries
cc = meson.get_compiler('c')

# Math library portably
m_dep = cc.find_library('m', required : false)

# Libdl is required by SQLite3 and by dladdr (sider --version)
dl_dep  = cc.find_library('dl', required : false)

# Enable threads in a portable way. Let meson do the hard work
thread_dep = dependency('threads')

# The following dependencies, if not found in the host, will be
# downloaded and statically linked

# Zlib
zlib_dep = dependency('zlib', fallback : ['zlib', 'zlib_dep'])

# SQLite3
sqlite_dep = dependency('sqlite3', version : '>= 3.28.0', fallback : ['sqlite', 'sqlite_dep'])

# HTSLib
htslib_dep = dependency('htslib', version : '>= 1.25', fallback : ['htslib', 'htslib_dep'])

# Libcheck framework is used for testing, so it is not
# required for building and installing
check_dep = dependency('check', version : '>= 0.15.0', required : false)

# Create a configuration structure
config = configuration_data()

# Defines
set_defines = [
  ['PACKAGE',           package],
  ['PACKAGE_NAME',      package_name],
  ['PACKAGE_BUGREPORT', package_bugreport],
  ['PACKAGE_STRING',    package_string],
  ['PACKAGE_VERSION',   version_t],
  ['VERSION',           version_t],
  ['SIDER_CC',          ' '.join([cc.get_id(), cc.version()])],
  ['SIDER_LD',          cc.get_linker_id()],
  ['SIDER_BUILDTYPE',   get_option('buildtype')],
  ['SIDER_HOST',        '-'.join([host_machine.cpu_family(), host_machine.system()])]
]

# Set config values
foreach define: set_defines
  config.set_quoted(define[0], define[1])
endforeach

# Whether each library comes from its wrap (subprojects/),
# for 'sider --version'
config.set10('SIDER_ZLIB_WRAP',   zlib_dep.type_name() == 'internal')
config.set10('SIDER_SQLITE_WRAP', sqlite_dep.type_name() == 'internal')
config.set10('SIDER_HTSLIB_WRAP', htslib_dep.type_name() == 'internal')

# Write macros to 'config.h.in' file
config_in = configure_file(
         output : 'config.h.in',
  configuration : config
)

# The version is dynamically generated according to
# the 'git tag and commit'
# Read config.h.in and replace the version template
# generating in turn config.h
config_out = vcs_tag(
         command : ['git', 'describe', '--tags', '--dirty=+'],
           input : config_in,
          output : 'config.h',
  replace_string : version_t
)

# Declare 'config.h' as dependency in order to obligate
# the build system to generate it before compiling
# Fix issue #1
config_dep = declare_dependency(sources : config_out)

# Sphinx documentation generator
sphinx_build = find_program('sphinx-build', required : false)

# All required deps
deps = [
  config_dep,
  thread_dep,
  sqlite_dep,
  htslib_dep,
  zlib_dep,
  m_dep,
  dl_dep
]

# Set the path to find 'config.h'
inc = include_directories('.')

# Build static library and executable
subdir('src')

# Testing
subdir('tests')

# Documentation
subdir('docs')

# The ChangeLog is generated from the git history
# in GNU style, at 'meson dist' and with 'ninja changelog'
git = find_program('git', required : false)
sh = find_program('sh', required : false)

changelog_args = [
  '-C', meson.project_source_root(), 'log', '--date=short',
  '--pretty=format:%ad  %an  <%ae>%n%n%w(76,8,8)%B'
]

if git.found()
  run_target('changelog',
    command : [git, changelog_args,
      '--output=' + join_paths(meson.project_build_root(), 'ChangeLog')]
  )

  # The dist directory is known only when 'meson dist' runs
  # ($MESON_DIST_ROOT): Let the shell expand it. git and its
  # arguments are passed as "$0" "$@", untouched by the shell
  if sh.found()
    meson.add_dist_script(sh, '-c',
      '"$0" "$@" --output="$MESON_DIST_ROOT/ChangeLog"',
      git.full_path(), changelog_args)
  endif
endif
