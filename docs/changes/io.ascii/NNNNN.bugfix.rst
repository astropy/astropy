Fixed a bug where ``ascii.ecsv`` writing a table whose first column contains a
string starting with ``#`` produced a line that was dropped as a comment when
the file was read back. Such values are now quoted on write.
