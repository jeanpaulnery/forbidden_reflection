include Makefile.inc

# --- Project Definitions ---
CODE = forbden
SRC_DIR = src
BUILD_DIR = build

PROG = $(BUILD_DIR)/$(CODE)

# --- Object Files ---
OBJS = $(BUILD_DIR)/main.o \
       $(BUILD_DIR)/integrate.o \
       $(BUILD_DIR)/options.o \
       $(BUILD_DIR)/io.o \
       $(BUILD_DIR)/krank_JP.o \
       $(BUILD_DIR)/types_and_functions.o \
       $(BUILD_DIR)/constants.o

# --- Paths and Libraries ---
LPATH = $(blaslapackLPATH) $(incLPATHnetcdf) $(incLPATHmpi) $(incLPATHfft) $(incLPATHomp)
IPATH = $(blaslapackIPATH) $(incIPATHnetcdf) $(incIPATHmpi) $(incIPATHfft) $(incIPATHomp)
LIBS = $(blaslapackLIBS) $(incLIBSnetcdf) $(incLIBSmpi) $(incLIBSomp) $(incLIBSfft)

# --- Compiler Flags ---
OPT = -O0 -fbacktrace -fcheck=all -finit-real=nan -finit-derived -fmax-errors=10 -DDEBUG_JP=0 -fopenmp
F90 = $(FC) $(LPATH) $(IPATH) $(MODULE_FLAG) $(BUILD_DIR) 
F90FLAGS = $(OPT) $(MODS) $(LIBS) -cpp

# --- Main Targets ---
all: $(PROG)

# Create the build directory if it doesn't exist
$(BUILD_DIR):
	mkdir -p $@

# Link the final executable
$(PROG): $(OBJS) | $(BUILD_DIR)
	$(F90) $(LDFLAGS) -o $@ $(OBJS) $(LIBS)
	@echo "SUCCESS! $(CODE) compiled successfully."

# Clean up build artifacts
clean:
	rm -rf $(BUILD_DIR)

# --- Explicit Compilation Rules (Dependency Chain) ---
# The $< variable automatically grabs the first dependency (the .f90 file in src/)
# The $@ variable automatically grabs the target name (the .o file in build/)

$(BUILD_DIR)/main.o: $(SRC_DIR)/main.f90 $(BUILD_DIR)/options.o $(BUILD_DIR)/integrate.o $(BUILD_DIR)/io.o $(BUILD_DIR)/krank_JP.o $(BUILD_DIR)/types_and_functions.o $(BUILD_DIR)/constants.o | $(BUILD_DIR)
	$(F90) $(F90FLAGS) -c $< $(LIBS) -o $@

$(BUILD_DIR)/integrate.o: $(SRC_DIR)/integrate.f90 $(BUILD_DIR)/io.o $(BUILD_DIR)/types_and_functions.o | $(BUILD_DIR)
	$(F90) $(F90FLAGS) -c $< $(LIBS) -o $@

$(BUILD_DIR)/io.o: $(SRC_DIR)/io.F90 $(BUILD_DIR)/krank_JP.o $(BUILD_DIR)/types_and_functions.o | $(BUILD_DIR)
	$(F90) $(F90FLAGS) -c $< $(LIBS) -o $@

$(BUILD_DIR)/options.o: $(SRC_DIR)/options.f90 $(BUILD_DIR)/constants.o | $(BUILD_DIR)
	$(F90) $(F90FLAGS) -c $< $(LIBS) -o $@

$(BUILD_DIR)/krank_JP.o: $(SRC_DIR)/krank_JP.f90 | $(BUILD_DIR)
	$(F90) $(F90FLAGS) -c $< $(LIBS) -o $@

$(BUILD_DIR)/types_and_functions.o: $(SRC_DIR)/types_and_functions.f90 $(BUILD_DIR)/constants.o | $(BUILD_DIR)
	$(F90) $(F90FLAGS) -c $< $(LIBS) -o $@

$(BUILD_DIR)/constants.o: $(SRC_DIR)/constants.f90 | $(BUILD_DIR)
	$(F90) $(F90FLAGS) -c $< $(LIBS) -o $@
