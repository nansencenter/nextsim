KERNEL := $(shell uname -s)

ifeq ($(KERNEL),Linux)
	LIBRARYNAME=libnextsim.so.1.0
else
	LIBRARYNAME=libnextsim.dylib
endif

LIB=$(LIBRARYNAME)
OBJECTDIR=$(NEXTSIMDIR)/objs/
DEPENDDIR=$(NEXTSIMDIR)/.deps/
LIBRARYDIR=$(NEXTSIMDIR)/lib/



CXXFLAGS += -std=c++14

# add g++ option flags
CXXFLAGS += -pedantic -ftemplate-depth-256 -Wno-inline -fpermissive -DNDEBUG

ifdef USE_OASIS
	CXXFLAGS += -DOASIS
	CXXFLAGS += -I$(NEXTSIMDIR)/modules/oasis/include
	LDFLAGS += -L$(NEXTSIMDIR)/lib -loasis
	CHAN = MPI1
endif

ifneq (,$(strip $(filter DEBUG,$(NEXTSIM_BUILD_TYPE))))
	CXXFLAGS := $(filter-out -O3 -pthread -DNDEBUG,$(CXXFLAGS))
	CXXFLAGS += -g -O1
	CXXFLAGS += -fsanitize=address,float-divide-by-zero -fno-omit-frame-pointer -fno-finite-math-only
ifneq ($(KERNEL),Linux)
	CXXFLAGS += -Wl,-no_pie
endif
endif

ifneq (,$(strip $(filter VALGRIND,$(NEXTSIM_BUILD_TYPE))))
	CXXFLAGS := $(filter-out -O3 -pthread -DNDEBUG,$(CXXFLAGS))
	CXXFLAGS += -g -O0
ifneq ($(KERNEL),Linux)
	CXXFLAGS += -Wl,-no_pie
endif
endif

ifdef NEXTSIM_COMPILE_VERBOSE
	CXXFLAGS += -v
endif

# add include paths
CXXFLAGS += -I$(NEXTSIMDIR)/core/include -I/usr/local/include -I$(MPI_INC_DIR)/
CXXFLAGS += -I$(BOOST_INCDIR)/ -I$(GMSH_DIR)/include
CXXFLAGS += -I$(NEXTSIMDIR)/contrib/mapx/include

ifeq ($(KERNEL),Linux)
	LDFLAGS += -shared -Wl,-soname,libnextsim.so.1
else
	ifeq ($(CXX),clang)
		CXXFLAGS += -stdlib=libc++
	endif

	LDFLAGS += -dynamiclib -Wl,-headerpad_max_install_names,-undefined,dynamic_lookup,-current_version,1.0,-install_name,$(LIBRARYDIR)$(LIBRARYNAME)

	ifeq ($(CXX),clang)
		LDFLAGS += -stdlib=libc++
	endif
endif

LDFLAGS += -ldl -lstdc++ #-lpthread #-lm -lrt

#boost
LDFLAGS += -Wl,-rpath,$(BOOST_LIBDIR)
LDFLAGS += -L$(BOOST_LIBDIR) -lboost_program_options -lboost_filesystem -lboost_serialization -lboost_mpi

# gmsh
ifeq ($(GMSH_LIB_DIR),)
	GMSH_LIB_DIR=$(GMSH_DIR)/lib
endif
LDFLAGS += -Wl,-rpath,$(GMSH_LIB_DIR)
LDFLAGS += -L$(GMSH_LIB_DIR) -lgmsh

# mapx
LDFLAGS += -Wl,-rpath,$(NEXTSIMDIR)/lib
LDFLAGS += -L$(NEXTSIMDIR)/lib -lmapx


# C++ files
CXXSRCDIR=.
CXXSRC=$(wildcard $(CXXSRCDIR)/*.cpp)

OBJS=$(CXXSRC:%.cpp=$(OBJECTDIR)%.o)
DEPS=$(CXXSRC:%.cpp=$(DEPENDDIR)%.d)

# Rules to always execute.
.PHONY: all clean mrproper

# Default action.
all: $(LIB)

# Delete the object files.
clean:
	$(RM) $(OBJS) $(DEPS) # $(CCOBJS) $(CCDEPS)

mrproper: clean
	$(RM) $(LIBRARYDIR)$(LIBRARYNAME)

# Rule for making the actual target
ifeq ($(KERNEL),Linux)
$(LIBRARYNAME): $(OBJS) #$(CCOBJS)
	@mkdir -p $(LIBRARYDIR)
	@echo "============================================"
	@echo Creating shared library $(LIBRARYDIR)$(LIBRARYNAME)
	@echo "============================================"
	$(CXX) $(CXXFLAGS) -o $(LIBRARYDIR)$@ $^ $(LDFLAGS)
	@ln -sf $@ $(LIBRARYDIR)libnextsim.so
	@ln -sf $@ $(LIBRARYDIR)libnextsim.so.1
else
$(LIBRARYNAME): $(OBJS) #$(CCOBJS)
	@mkdir -p $(LIBRARYDIR)
	@echo "============================================"
	@echo Creating shared library $(LIBRARYDIR)$(LIBRARYNAME)
	@echo "============================================"
	$(CXX) $(CXXFLAGS) -o $(LIBRARYDIR)$@ $^ $(LDFLAGS)
	@ln -sf $@ $(LIBRARYDIR)libnextsim.dylib.0
	@ln -sf $@ $(LIBRARYDIR)libnextsim.dylib.1
endif

# Rules for object files from cpp files
$(OBJECTDIR)%.o: %.cpp
	@mkdir -p $(OBJECTDIR) # $(dir $@)
	$(CXX) -o $@ -c $< $(CXXFLAGS)

# Make dependancy rules
$(DEPENDDIR)%.d: %.cpp
	@mkdir -p $(DEPENDDIR)
	@$(SHELL) -ec '$(CXX) -M $(CXXFLAGS) $< | sed "s^$*.o^$(OBJECTDIR)$*.o^" > $@'


# The compilation depends on this Makefile.
$(OBJS): Makefile

# Include the dependency files
-include $(DEPS)
