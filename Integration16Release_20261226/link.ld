ENTRY(_start)
SECTIONS {
 . = 0x08000000;
 .text : { KEEP(*(.entry16)) KEEP(*(.text*)) *(.rodata*) }
 .ARM.exidx : { *(.ARM.exidx*) }
 .data : { *(.data*) }
 .bss : { *(.bss*) }
}

